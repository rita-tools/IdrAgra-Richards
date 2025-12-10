module mod_solve_balance
use mod_databases, only: soil_db, crop_db, irr_db
use mod_soil, only: soil_layer_status
use mod_settings, only: pars, arg
use mod_utility, only: rk, no_value, itop, ftop, proportion, pause_and_stop
use mod_logger, only: loge, logw, logi
use mod_et, only: distribute_et, evaporate, evaporate_pond, get_wet_fraction, &
                & get_exposed_fraction, adjust_p, get_kc_max, calculate_stress
use mod_runoff, only: get_cn, get_runoff, calc_interception
use mod_percolation, only: percolate
use mod_spacetime, only: to_hourly_et0, to_hourly_rain
use mod_output, only: print_iterations_log
implicit none
private
public :: solve_cell_balance

contains

! solves soil balance for a single cell in a single day
subroutine solve_cell_balance(h_rain, h_et0,                                     &!<--weather
                            & c_id, kc_b, lai, cn_pheno,                         &!<--crop
                            & s_id, h_pond, fw, fe, lyr,                         &!<--soil
                            & h_e_24, h_inf_24, h_runoff,                        &!<--fluxes (actually some other fluxes are in "lyr" todo: eventually clean up)
                            & h_irr, slope, irr_method, date, cell, kc_max, p_raw)!<--other

    character(len=10), intent(in) :: date
    real(rk), intent(in) :: h_rain, h_et0, kc_b, lai, slope, cn_pheno, kc_max, fe
    integer, intent(in) :: c_id, s_id, irr_method, cell
    real(rk), intent(inout) :: h_pond, fw, p_raw
    type(soil_layer_status), intent(inout) :: lyr(:)
    real(rk), dimension(24), intent(inout) :: h_inf_24, h_e_24
    real(rk), intent(out) :: h_irr, h_runoff

    real(rk), dimension(24) :: h_et0_24, h_irr_24, h_rain_24
    integer :: lyr_n, hr
    real(rk) :: cn, h_next_lyr, h_intercept, few, h_rain_net, h_irr_net
    real(rk) :: h_rain_ground, h_irr_above, h_irr_ground, h_perc_in, h_perc_out

    ! ########## Daily part ##########

    ! if fw might have changed since yesterday (i.e. drip irrigated cell), update it along with p_raw
    ! (p_raw was obtained in calc_daily_irrigation() using fw from yesterday)
    if (fw < 1._rk .or. irr_db(irr_method)%fw < 1._rk) then
        fw = get_wet_fraction(fw, h_pond, h_rain, h_irr, irr_method)
        p_raw = adjust_p(h_et0, kc_max, kc_b, c_id, min(fw, fe))
    end if
    few = min(fe, fw) ! FAO56 eq. 75

    ! Calculates interception of rain and/or irrigation (if above canopy)
    if (irr_db(irr_method)%above_canopy) then
        h_irr_above = h_irr; h_irr_ground = 0.0
    else
        h_irr_above = 0.0; h_irr_ground = h_irr
    end if
    h_intercept = calc_interception(h_rain + h_irr_above, lai, c_id)
    h_rain_ground = h_rain - h_intercept * proportion(h_rain, h_irr)
    h_irr_ground = merge(h_irr_above - h_intercept * proportion(h_irr_above, h_rain), h_irr_ground, h_irr_ground==0._rk)

    ! Calculates runoff from rain and/or irrigation
    cn = get_cn(s_id, c_id, slope, lyr(1)%h_, cn_pheno)
    h_runoff = get_runoff(cn, h_rain_ground) ! Currently, runoff is not calculated for below-canopy irrigation, for consistency with v2.
                                             ! todo: implement in a way that is reasonable
    h_rain_net = h_rain_ground - h_runoff * proportion(h_rain_ground, h_irr_ground)
    h_irr_net = h_irr_ground - h_runoff * proportion(h_irr_ground, h_rain_ground)

    ! Spreads daily values into hourly ones
    h_irr_24 = h_irr_net * irr_db(irr_method)%irr_hours
    h_rain_24 = to_hourly_rain(h_rain_net)
    h_et0_24 = to_hourly_et0(h_et0)

    ! ########## Hourly part ##########

    hour_by_hour: do hr = 1, 24

        ! Future: it would be nice to update fw here using hourly rain, but the FAO approach requires a daily pars%signif_rain threshold
        !         (also consider that fw update is only relevant for those cells that are drip-irrigated)
        !         technically, one would then have to update p_raw, if we confirm that it depends on few

        h_perc_out = 0._rk

        layer_by_layer: do lyr_n = 1, size(lyr)

            h_perc_in = h_perc_out

            ! If this isn't the last layer, access the next layer's moisture (used to cap percolation)
            if (lyr_n < size(lyr)) then
                h_next_lyr = lyr(lyr_n+1)%h_
            else
                h_next_lyr = no_value
            end if

            call solve_layer_balance(date, hr, cell, lyr_n,                      &!<--info (space-time collocation of the layer)
                                    & s_id, lyr(lyr_n), few, h_next_lyr, h_pond, &!<--soil-water status
                                    & h_rain_24(hr) + h_irr_24(hr), h_perc_in,   &!<--water in
                                    & h_et0_24(hr), h_e_24(hr), h_perc_out,      &!<--water out
                                    & kc_b, kc_max, p_raw, h_inf_24(hr)          )!<--misc

        end do layer_by_layer

    end do hour_by_hour
end subroutine solve_cell_balance

! Solves the soil balance for a single layer in a single hour
subroutine solve_layer_balance(date, hr, cell, lyr_n,               &!<--info (space-time collocation of the layer)
                              & s_id, lyr, few, h_next_lyr, h_pond, &!<--soil-water status
                              & h_surf_net, h_perc_in,              &!<--water in
                              & h_et0, h_e, h_perc_out,             &!<--water out
                              & kc_b, kc_max, p_raw, h_inf          )!<--misc

    character(len=10), intent(in) :: date
    integer, intent(in) :: hr, cell, lyr_n, s_id ! Hour of the day, cell ID, number of soil layer, soil ID
    type(soil_layer_status), intent(inout) :: lyr
    real(rk), intent(in) :: h_surf_net   ! "net surface water", i.e. rain and/or irrigation (mm) minus runoff, this hour. Actual infiltration will depend on ponding (see h_inf).
    real(rk), intent(in) :: h_et0        ! Reference evapotranspiration (mm) as defined by FAO56
    real(rk), intent(in) :: kc_b, kc_max ! today's base and maximum crop coefficients
    real(rk), intent(in) :: p_raw        ! fraction of total available water that is readily available (RAW)
    real(rk), intent(in) :: few          ! fraction of soil that is exposed and (potentially) wet
    real(rk), intent(in) :: h_next_lyr   ! water (mm) stored in the next layer (yr_n+1)
    real(rk), intent(in) :: h_perc_in    ! water (mm) percolating into this layer this hour
    real(rk), intent(out) :: h_perc_out  ! water (mm) percolating out of this layer this hour
    real(rk), intent(inout) :: h_pond    ! current height (mm) of the pond above the profile
    real(rk), intent(inout) :: h_e       ! actual amount of water (mm) evaporating out of the first layer this hour
    real(rk), intent(inout) :: h_inf     ! actual amount of water (mm) infiltrating into the first layer this hour (usually == h_surf_net; can be higher if pond was already present, or lower if h_surf_net creates ponding)

    real(rk) :: h_pond_temp, h_e_temp, h_inf_temp ! substitutes for variables related to first layer only, used to prevent the originals being overwritten in deep layers

    logical :: is_stable, unstable_flag
    integer :: f, hr_fracs
    real(rk) :: h_e_f, h_t_f, h_perc_f, h_inf_f
    real(rk) :: h_t
    integer, parameter :: max_hr_frac = 4 ! e.g. max_hr_frac = 4 reduces time-step down to 15 minutes (60/4) if stable state is not reached at 60, 30 or 20 minutes
    unstable_flag = .false.

    ! Tries to solve the balance at a hourly time-step
    h_pond_temp = h_pond
    call iterate_lyr_balance(hr, h_surf_net, h_et0,                         &
                            & lyr_n, s_id, date, cell, kc_max, p_raw, few, lyr, kc_b, &
                            & h_next_lyr, h_perc_in, h_pond_temp,                     &
                            & h_e_temp, h_t, h_perc_out, h_inf_temp, is_stable        )

    ! If that didn't work (i.e. stable state was not reached), divides the hour into smaller fractions and tries to solve each
    if (.not. is_stable) then
        increase_precision: do hr_fracs = 2, max_hr_frac ! setting max_hr_frac at 1 skips this loop entirely
            h_e_temp=0._rk; h_t=0._rk; h_perc_out=0._rk; h_inf_temp=0._rk
            h_pond_temp = h_pond
            unstable_flag = .false.

            do f = 1, hr_fracs

                call iterate_lyr_balance(hr, h_surf_net/hr_fracs, h_et0/hr_fracs, &
                                        & lyr_n, s_id, date, cell, kc_max, p_raw, few, lyr, kc_b,             &
                                        & h_next_lyr, h_perc_in/hr_fracs, h_pond_temp,                        &
                                        & h_e_f, h_t_f, h_perc_f, h_inf_f, is_stable, hour_fractions = hr_fracs)

                h_t        = h_t        + h_t_f
                h_perc_out = h_perc_out + h_perc_f
                h_e_temp   = h_e_temp   + h_e_f
                h_inf_temp = h_inf_temp + h_inf_f

                if (.not. is_stable) then
                    if (hr_fracs < max_hr_frac) then
                        cycle increase_precision ! Cycles the outer loop
                    else
                        unstable_flag = .true. ! Continues at the max precision level, but notes that convergence wasn't reached at least once ("converged" might be overwritten later in the hour)
                        ! call note_unstable_state(date, cell, lyr_n, discrepancy) future: print uncertainty in an output file (define "discrepancy; it could be an output of iterate_lyr_balance())
                    end if
                end if

            end do
        end do increase_precision
    end if

    if (.not. is_stable .or. unstable_flag) then
        call logw("soil moisture didn't reach stable state after"//itop(pars%n_iterations)//"iterations performed at a"//&
                 &ftop(60._rk/real(max_hr_frac))//"minutes time-step.", date, cell, lyr_n, hr)
    end if

    ! Passes outputs
    if (lyr_n == 1) then
        h_pond = h_pond_temp
        h_e = h_e_temp             ! evaporation
        h_inf = h_inf_temp         ! infiltration
    end if
    lyr%h_t_24(hr) = h_t           ! transpiration
    lyr%h_perc_24(hr) = h_perc_out ! percolation
end subroutine solve_layer_balance

subroutine iterate_lyr_balance(hr, h_surf_net, h_et0, &
                              lyr_n, s_id, date, cell, kc_max, p_raw, few, lyr, kc_b, &
                              h_next_lyr, h_perc_in, h_pond,                &
                              h_e, h_t, h_perc_out, h_inf, is_stable, hour_fractions)
    type(soil_layer_status), intent(inout) :: lyr
    real(rk), intent(in)    :: h_surf_net, h_et0, kc_max, p_raw, few, h_next_lyr, kc_b
    integer,  intent(in)    :: lyr_n, s_id, cell, hr
    character(len=10), intent(in) :: date
    real(rk), intent(in)    :: h_perc_in
    real(rk), intent(inout) :: h_pond
    real(rk), intent(out)   :: h_e, h_t, h_perc_out, h_inf
    logical,  intent(out)   :: is_stable
    integer, optional, intent(in) :: hour_fractions

    integer  :: i, fr
    real(rk) :: h_sat, h_res, h_inf_pond, h_inf_rain, pond_scale, h_pond_new, h_e_pond, h_e_soil, k_sat
    real(rk) :: h_0, h_old, h_new, h_mean
    real(rk) :: h_free_next_lyr, k_stress

    if (present(hour_fractions)) then
        fr = hour_fractions
    else
        fr = 1
    end if

    h_sat = soil_db(s_id)%t_sat(lyr_n) * soil_db(s_id)%thickness(lyr_n)
    h_res = soil_db(s_id)%t_res(lyr_n) * soil_db(s_id)%thickness(lyr_n)
    k_sat = soil_db(s_id)%k_sat(lyr_n) / fr

    is_stable = .false.

    h_0 = lyr%h_
    h_old = h_0
    h_new = no_value

    ! Currently, infiltration from rain and irrigation (h_surf_net) is only capped by the layer's saturation, while infiltration from pond is also capped by the layer's k_sat.
    ! This is a compromise to allow reasonable comparisons with v2 (where infiltration is not capped by k_sat) while still simulating ponding in a semi-realistic way

    ! If at the start of the hour there is ponding, rain and irrigation go towards raising it
    if (lyr_n == 1) then
        if (h_pond > 0._rk) then
            h_pond = h_pond + h_surf_net
            h_inf_rain = 0._rk
        else
            h_inf_rain = h_surf_net
        end if
    else
        h_inf = 0; h_inf_rain = 0._rk; h_inf_pond = 0._rk
    end if

    ! Performing the first iteration assuming h_mean = h_0 is sound - if after computing fluxes h_new = h_old, it means inputs and outputs balance out.
    h_mean = h_0 ! future: generally, it's more common for soils to be drying rather than being at a stable/increasing moisture:
                 !         could initializing h_mean < h_0 help reaching stable state earlier --> improve performance?

    do i = 1, max(1, pars%n_iterations)

        h_e = 0._rk; h_t = 0._rk; h_perc_out = 0._rk; h_inf_pond = 0._rk; h_e_pond = 0._rk; h_e_soil = 0._rk
        h_pond_new = h_pond

        ! Deals with infiltration and evaporation
        if (lyr_n == 1) then
            pond_scale = 0._rk

            if (h_pond > 0._rk) then
                h_e_pond = h_et0 * (kc_max - kc_b) * few ! Uses all of the "evaporation power of the atmosphere" that is not used for transpiration.
                                                         ! (this is equal to using evaporate() with kr = 1) [using fc would be clearer but if pond is present few = fc]
                                                         ! todo: consider using "h_e = h_et0*kc_max - h_t" instead (make sure this is after h_t calculation)
                h_inf_pond = min(h_pond, k_sat)

                if (h_pond < h_e_pond + h_inf_pond) then
                    pond_scale = h_pond / max(h_e_pond + h_inf_pond, tiny(1._rk)) ! "tiny()" guards against divide-by-zero if values are really small
                    h_e_pond   = h_e_pond   * pond_scale
                    h_inf_pond = h_inf_pond * pond_scale ! todo: can we do this using redistribute_fluxes() instead? Seems cleaner, but how would we deal with h_e scale correction (see below)? ! todo: consider reducing infiltration gradually the longer ponding lasts (https://doi.org/10.1016/j.agwat.2017.12.019)
                    h_pond_new = 0._rk
                else
                    h_pond_new = h_pond - (h_e_pond + h_inf_pond)
                end if
            end if

            if (h_pond_new == 0._rk) then ! Not an "else" statement - pond might have disappeared midway through the hour
                h_e_soil = evaporate(kc_b, h_mean, few, s_id, kc_max, h_et0) * (1._rk - pond_scale) ! Scale correction might not be 100% sound, but should be close enough todo: verify logic
            end if
            h_e = h_e_pond + h_e_soil
            h_inf = h_inf_pond + h_inf_rain
        end if

        ! Deals with transpiration
        if (lyr%k_expl > 0._rk) then
            k_stress = calculate_stress(h_mean, lyr%k_expl, s_id, lyr_n, p_raw)
            h_t = h_et0 * lyr%et_frac * k_stress * kc_b
            !if (lyr_n == 1) h_t = 0._rk ! todo remove, for testing only 
        else
            h_t = 0._rk
        end if

        ! Deals with percolation (out of the layer)
        h_perc_out = percolate(h_mean, s_id, lyr_n) / fr
        if (h_next_lyr /= no_value) then ! If this isn't the last layer, percolation is capped by the next layer's saturation
            h_free_next_lyr = soil_db(s_id)%t_sat(lyr_n+1) * soil_db(s_id)%thickness(lyr_n+1) - h_next_lyr
            h_perc_out = min(h_perc_out, max(0._rk, h_free_next_lyr))
        end if

        ! Solves the balance equation, updating h_new
        h_new = h_0 - h_t - h_perc_out - h_e + h_inf + h_perc_in ! for layer 1 we have h_perc_in == 0 and for layers >1 we have h_e == h_inf == 0

        ! Ensures mass balance is conserved if the calculated humidity is above saturation or below residual humidity
        if (h_new > h_sat .or. h_new < h_res) then
            call fix_out_of_bounds_h(date, lyr_n, cell, hr, h_new, h_sat, h_res, h_perc_out, h_t, h_e, h_pond_new, h_inf)
        end if

        ! Checks whether the difference with the previous iteration is low enough - if so, stable state has been reached
        if (abs(h_new - h_old) <= pars%h_converg) then
            is_stable = .true.
            exit
        else
            if (arg%verbose) then
                call print_iterations_log(i, h_new, h_old, h_0, h_perc_out, h_t, h_e, h_inf_pond, h_surf_net, date)
            end if

            ! Preparations for the next iteration
            h_mean = ((h_old + h_new)/2._rk + h_mean)/2._rk
            h_old = h_new
        end if
    end do
 
    ! update state
    if (lyr_n == 1) then
        h_pond = h_pond_new
    end if
    lyr%h_ = h_new
end subroutine iterate_lyr_balance

subroutine fix_out_of_bounds_h(date, lyr_n, cell, hr, h_new, h_sat, h_res, h_perc_out, h_t, h_e, h_pond, h_inf)
    character(len=10), intent(in) :: date
    integer, intent(in) :: lyr_n, cell, hr
    real(rk), intent(in) :: h_sat, h_res
    real(rk), intent(inout) :: h_new, h_perc_out, h_t, h_e, h_pond, h_inf

    real(rk) :: surplus, deficit

    if (h_new > h_sat) then
        surplus = h_new - h_sat
        if (lyr_n == 1) then
            h_pond = h_pond + surplus
            h_inf = h_inf - surplus
        else
            ! future: after implementing capillary uptake, this will probably not hold true
            call logw("exceeding saturation by"//ftop(h_new - h_sat)//"mm. This should not happen: water entering deeper &
                     &layers should be capped by saturation. Investigate!", date, cell, lyr_n, hr)
        end if
        h_new = h_sat
    end if

    if (h_new < h_res) then
        deficit = h_res - h_new
        if (lyr_n == 1) then
            call redistribute_fluxes(deficit, h_perc_out, h_t, h_e)
        else
            call redistribute_fluxes(deficit, h_perc_out, h_t)
        end if
        h_new = h_res
    end if
end subroutine fix_out_of_bounds_h

! decreases output fluxes proportionally so that the total reduction equals the deficit
subroutine redistribute_fluxes(deficit, flux1, flux2, flux3)
    real(rk), intent(in) :: deficit ! (positive) todo: consider using abs()
    real(rk), intent(inout) :: flux1, flux2
    real(rk), optional, intent(inout) :: flux3

    real(rk) :: total_flux, scale

    total_flux = flux1 + flux2
    if (present(flux3)) total_flux = total_flux + flux3

    if (total_flux > 0._rk) then
        scale = max(0._rk, (total_flux - deficit) / total_flux)
        flux1 = flux1 * scale
        flux2 = flux2 * scale
        if (present(flux3)) flux3 = flux3 * scale
    else
        flux1 = 0._rk
        flux2 = 0._rk
        if (present(flux3)) flux3 = 0._rk
    end if
end subroutine redistribute_fluxes

end module mod_solve_balance