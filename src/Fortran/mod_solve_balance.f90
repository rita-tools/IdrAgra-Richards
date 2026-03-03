module mod_solve_balance
use mod_databases, only: soil_db, crop_db, irr_db
use mod_soil, only: soil_layer_status, lyr_depth_mm
use mod_settings, only: pars, arg, opts, is_control_cell
use mod_utility, only: rk, no_value, itop, ftop, proportion, pause_and_stop
use mod_logger, only: loge, logw, logi
use mod_et, only: distribute_et, evaporate, get_wet_fraction, &
                & get_exposed_fraction, adjust_p, get_kc_max, calculate_stress
use mod_runoff, only: get_cn, get_runoff, calc_interception
use mod_percolation, only: percolate, capillary_rise, distribute_cap_rise, set_darcy_fluxes
use mod_spacetime, only: to_hourly_et0, to_hourly_rain
use mod_output, only: print_iterations_log
use mod_decision_tables, only: consult_decision_table
implicit none
private
public :: solve_cell_balance

contains

! solves soil balance for a single cell in a single day
subroutine solve_cell_balance(h_rain, h_et0, dlh,                        &!<--weather
                            & c_id, kc_b, lai, cn_pheno, root_z,         &!<--crop
                            & s_id, h_pond, fw, fe, lyr,                 &!<--soil
                            & h_e_24, h_inf_24, h_runoff,                &!<--fluxes (actually some other fluxes are in "lyr" todo: eventually clean up)
                            & slope, irr_method, cell_area, wtable_z,    &!<--cell info
                            & h_irr, date, cell, kc_max, p_raw, dtbl_args)!<--other

    character(len=10), intent(in) :: date
    real(rk), intent(in) :: h_rain, h_et0, kc_b, lai, slope, cn_pheno, kc_max, fe, dtbl_args(:), cell_area, root_z, wtable_z, dlh
    integer, intent(in) :: c_id, s_id, irr_method, cell
    real(rk), intent(inout) :: h_pond, fw, p_raw, h_irr
    type(soil_layer_status), intent(inout) :: lyr(:)
    real(rk), dimension(24), intent(inout) :: h_inf_24, h_e_24
    real(rk), intent(out) :: h_runoff

    real(rk), dimension(24) :: h_et0_24, h_irr_24, h_rain_24
    integer :: lyr_n, hr
    real(rk) :: cn, h_intercept, few, h_rain_net, h_irr_net, h_surf_drain, h_cap_rise, surplus, perc_cap_hour
    real(rk) :: h_rain_ground, h_irr_above, h_irr_ground, h_perc_in, h_perc_out, darcy_q(size(lyr))
    logical :: is_a_dry_but_closed_paddy, is_saturated(size(lyr))

    ! ########## Daily part ##########

    ! if fw might have changed since yesterday (i.e. drip irrigated cell), update it along with p_raw
    ! (p_raw was obtained in calc_daily_irrigation() using fw from yesterday)
    if (fw < 1._rk .or. irr_db(irr_method)%fw < 1._rk) then
        fw = get_wet_fraction(fw, h_pond, h_rain, h_irr, irr_method)
        p_raw = adjust_p(h_et0, kc_max, kc_b, c_id, min(fw, fe))
    end if
    few = min(fe, fw) ! FAO56 eq. 75

    ! Calculates interception of rain and/or irrigation (if above canopy)
    ! Keeps the two fluxes separate to be able to deal with them differently later on (e.g. runoff calculation, spread to hourly values...)
    if (irr_db(irr_method)%above_canopy) then
        h_irr_above = h_irr; h_irr_ground = 0._rk
    else
        h_irr_above = 0._rk; h_irr_ground = h_irr
    end if
    h_intercept = calc_interception(h_rain + h_irr_above, lai, c_id)
    h_rain_ground = h_rain - h_intercept * proportion(h_rain, h_irr)
    h_irr_ground = merge(h_irr_above - h_intercept * proportion(h_irr_above, h_rain), h_irr_ground, h_irr_ground==0._rk)

    ! drains ponding (partially or completely) in 2 scenarios:
    !   1. the decision table requested it (i.e. farmer action)
    !   2. the pond exceeds a maximum height (e.g. 20 mm)(max is reduced according to slope)
    if (h_pond > 0) then
        call drain_pond(slope, cell_area, h_pond, h_surf_drain,                              &!<--actual input/outputs
                       & dtbl_args, cell, date, c_id, s_id, irr_method, lyr(:)%et_frac, p_raw)!<--needed for consult_decision_table()
    else
        h_surf_drain = 0._rk
    end if

    ! Calculates runoff from rain and/or irrigation*
    is_a_dry_but_closed_paddy = .false. ! future: implement this logic (how? needs a lot of info that we don't track). Most commonly, it can happen in the case of AWD.
    if (h_pond > 0._rk .or. is_a_dry_but_closed_paddy) then
        h_runoff = 0._rk ! no runoff when there is ponding already
    else
        cn = get_cn(s_id, c_id, slope, lyr(1)%h_, cn_pheno)
        h_runoff = get_runoff(cn, h_rain_ground) ! *Currently, runoff is not calculated for below-canopy irrigation, for consistency with v2.
                                                 ! The logic is that the farmer would not irrigate in a way that causes runoff.
                                                 ! todo: implement in a way that is reasonable (e.g. only for flood irrigation?)
    end if
    h_rain_net = h_rain_ground - h_runoff * proportion(h_rain_ground, h_irr_ground)
    h_irr_net = h_irr_ground - h_runoff * proportion(h_irr_ground, h_rain_ground)

    h_runoff = h_runoff + h_surf_drain ! only adds drained water to runoff after calculating infiltration
                                       ! (the drainage is assumed to happen right at the start of the day; after draining, rain/irrigation can infiltrate/runoff as usual)
                                       ! future: this kinda works for rice paddies, but maybe not for a very steep slope with fast drainage, where an hourly approach would be better

    ! Spreads daily values into hourly ones
    h_irr_24 = h_irr_net * irr_db(irr_method)%irr_hours
    h_rain_24 = to_hourly_rain(h_rain_net)
    h_et0_24 = to_hourly_et0(h_et0, dlh)

    ! ########## Hourly part ##########

    hour_by_hour: do hr = 1, 24

        ! Future: it would be nice to update fw here using hourly rain, but the FAO approach requires a daily pars%signif_rain threshold
        !         (also consider that fw update would only be relevant for those cells where irr_db(irr_method)%fw < 1._rk) )
        !         technically, one would then have to update p_raw, if we confirm/decide that it depends on few (see adjust_p)

        h_perc_out = 0._rk

        call check_saturation_status(lyr(:), s_id, wtable_z, is_saturated)
        call set_darcy_fluxes(h_pond, wtable_z, s_id, is_saturated(:), darcy_q(:))

        if (opts%cap_rise_is_enabled) then
            h_cap_rise = capillary_rise(root_z, wtable_z, h_et0_24(hr), h_et0_24(hr)*kc_b, &
                                       & lyr(:), soil_db(s_id)%liu, cell, s_id, date, hr   )
            call distribute_cap_rise(h_cap_rise, root_z, s_id, hr, lyr(:)) ! Distributes capillary rise into the layers (total lyr(:)%cap_rise amount may be larger than h_cap_rise, which refers only to explored layers)
        else
            lyr(:)%h_capil_24(hr) = 0._rk
        end if

        layer_by_layer: do lyr_n = 1, size(lyr)

            h_perc_in = h_perc_out

            ! Computes the percolation cap for the current layer, so that the
            ! next layer doesn't receive more water than it will be able to store
            call calc_percolation_cap(s_id, lyr_n, lyr, wtable_z, darcy_q, perc_cap_hour)

            call solve_layer_balance(date, hr, cell, lyr_n, perc_cap_hour,                          &!<--info (space-time collocation of the layer)
                                    & s_id, lyr(lyr_n), few, is_saturated(lyr_n), h_pond, wtable_z, &!<--soil-water status
                                    & h_rain_24(hr) + h_irr_24(hr), h_perc_in, darcy_q(:),          &!<--water in
                                    & h_et0_24(hr), h_e_24(hr), h_perc_out,                         &!<--water out
                                    & kc_b, kc_max, p_raw, h_inf_24(hr), surplus                    )!<--misc

            if (surplus > 0._rk) call push_up_excess_water(surplus, h_pond, lyr_n, s_id, lyr(:), date, cell, hr)

            ! call drain_pond(...) future: implement hourly drainage

        end do layer_by_layer

    end do hour_by_hour
end subroutine solve_cell_balance

! Solves the soil balance for a single layer in a single hour
subroutine solve_layer_balance(date, hr, cell, lyr_n, perc_cap_hour,           &!<--info (space-time collocation of the layer)
                              & s_id, lyr, few, is_saturated, h_pond, wtable_z, &!<--soil-water status
                              & h_surf_net, h_perc_in, darcy_q,                 &!<--water in
                              & h_et0, h_e, h_perc_out,                         &!<--water out
                              & kc_b, kc_max, p_raw, h_inf, surplus             )!<--misc

    character(len=10), intent(in) :: date
    integer, intent(in) :: hr, cell, lyr_n, s_id ! Hour of the day, cell ID, number of soil layer, soil ID
    type(soil_layer_status), intent(inout) :: lyr
    real(rk), intent(in) :: perc_cap_hour ! free storage capacity in the next layer (mm); used to cap percolation
    real(rk), intent(in) :: h_surf_net   ! "net surface water", i.e. rain and/or irrigation (mm) minus runoff, this hour. Actual infiltration will depend on ponding (see h_inf).
    real(rk), intent(in) :: h_et0        ! Reference evapotranspiration (mm) as defined by FAO56
    real(rk), intent(in) :: kc_b, kc_max ! today's base and maximum crop coefficients
    real(rk), intent(in) :: p_raw        ! fraction of total available water that is readily available (RAW)
    real(rk), intent(in) :: few          ! fraction of soil that is exposed and (potentially) wet
    logical, intent(in) :: is_saturated  ! Whether the layer is saturated at the beginning of the hour (contiguous saturated layers are treated as a single "block" when calculating percolation, using q_darcy as h_perc_out)
    real(rk), intent(in) :: wtable_z     ! groundwater depth from soil surface (m)
    real(rk), intent(in) :: h_perc_in    ! water (mm) percolating into this layer this hour
    real(rk), intent(out) :: h_perc_out  ! water (mm) percolating out of this layer this hour
    real(rk), intent(inout) :: h_pond    ! current height (mm) of the pond above the profile
    real(rk), intent(inout) :: h_e       ! actual amount of water (mm) evaporating out of the first layer this hour
    real(rk), intent(inout) :: h_inf     ! actual amount of water (mm) infiltrating into the first layer this hour (usually == h_surf_net; can be higher if pond was already present, or lower if h_surf_net creates ponding)
    real(rk), intent(inout) :: darcy_q(:)! darcy fluxes (mm/hr) for each layer (used instead of h_perc_in whenever /= no_value)
    real(rk), intent(out) :: surplus     ! surplus water (mm) that couldn't be stored in the layer (i.e. when above saturation)

    real(rk) :: h_pond_temp, h_e_temp, h_inf_temp ! substitutes for variables related to first layer only, used to prevent the originals being overwritten in deep layers

    logical :: is_stable, unstable_flag
    integer :: f, hr_fracs
    real(rk) :: h_e_f, h_t_f, h_perc_f, h_inf_f
    real(rk) :: h_t
    unstable_flag = .false.

    ! Tries to solve the balance at a hourly time-step
    h_pond_temp = h_pond
    call iterate_lyr_balance(hr, h_surf_net, h_et0, surplus, perc_cap_hour,             &
                            & lyr_n, s_id, date, cell, kc_max, p_raw, few, lyr, kc_b,     &
                            & is_saturated, h_perc_in, h_pond_temp, wtable_z, darcy_q(:), &
                            & h_e_temp, h_t, h_perc_out, h_inf_temp, is_stable            )

    ! If that didn't work (i.e. stable state was not reached), divides the hour into smaller fractions and tries to solve each
    if (.not. is_stable) then
        increase_precision: do hr_fracs = 2, pars%max_hr_frac ! setting max_hr_frac at 1 skips this loop entirely
            h_e_temp=0._rk; h_t=0._rk; h_perc_out=0._rk; h_inf_temp=0._rk
            h_pond_temp = h_pond
            unstable_flag = .false.

            do f = 1, hr_fracs

                call iterate_lyr_balance(hr, h_surf_net/hr_fracs, h_et0/hr_fracs, surplus, perc_cap_hour,    &
                                        & lyr_n, s_id, date, cell, kc_max, p_raw, few, lyr, kc_b,              &
                                        & is_saturated, h_perc_in/hr_fracs, h_pond_temp, wtable_z, darcy_q(:), &
                                        & h_e_f, h_t_f, h_perc_f, h_inf_f, is_stable, hour_fractions = hr_fracs)

                h_t        = h_t        + h_t_f
                h_perc_out = h_perc_out + h_perc_f
                h_e_temp   = h_e_temp   + h_e_f
                h_inf_temp = h_inf_temp + h_inf_f

                if (.not. is_stable) then
                    if (hr_fracs < pars%max_hr_frac) then
                        cycle increase_precision ! Cycles the outer loop: restarts the hour at an higher precision level
                    else
                        unstable_flag = .true. ! Continues at the max precision level, but notes that convergence wasn't reached at least once ("converged" might be overwritten later in the hour)
                        ! call note_unstable_state(date, cell, lyr_n, discrepancy) future: print uncertainty in an output file (define "discrepancy"; it could be an output of iterate_lyr_balance())
                    end if
                end if

            end do
        end do increase_precision
    end if

    if (.not. is_stable .or. unstable_flag) then
        call logw("soil moisture didn't reach stable state after"//itop(pars%n_iterations)//"iterations performed at a"//&
                 &ftop(60._rk/real(pars%max_hr_frac))//"minutes time-step.", date, cell, lyr_n, hr)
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

! The core of the soil balance model. Edit carefully.
subroutine iterate_lyr_balance(hr, h_surf_net, h_et0, surplus, perc_cap_hour,       &
                              lyr_n, s_id, date, cell, kc_max, p_raw, few, lyr, kc_b, &
                              is_saturated, h_perc_in, h_pond, wtable_z, darcy_q,     &
                              h_e, h_t, h_perc_out, h_inf, is_stable, hour_fractions  )
    type(soil_layer_status), intent(inout) :: lyr
    real(rk), intent(in)    :: h_surf_net, h_et0, kc_max, p_raw, few, kc_b, wtable_z, perc_cap_hour
    integer,  intent(in)    :: lyr_n, s_id, cell, hr
    character(len=10), intent(in) :: date
    real(rk), intent(in)    :: h_perc_in
    logical, intent(in) :: is_saturated
    real(rk), intent(inout) :: darcy_q(:)
    real(rk), intent(inout) :: h_pond
    real(rk), intent(out)   :: h_e, h_t, h_perc_out, h_inf, surplus
    logical,  intent(out)   :: is_stable
    integer, optional, intent(in) :: hour_fractions

    integer  :: i, fr, tot_lyrs
    real(rk) :: h_sat, h_res, h_inf_pond, h_inf_rain, pond_scale, h_pond_new, h_e_pond, h_e_soil, k_sat
    real(rk) :: h_0, h_old, h_new, h_mean
    real(rk) :: k_stress

    tot_lyrs = size(darcy_q(:))

    if (present(hour_fractions)) then
        fr = hour_fractions ! time-step is reduced to a fraction of the hour (e.g. if fr=2, time-step is 30 minutes)
    else
        fr = 1              ! It's the full hour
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

        h_e = 0._rk; h_t = 0._rk; h_perc_out = 0._rk; h_inf_pond = 0._rk; h_e_pond = 0._rk; h_e_soil = 0._rk; surplus = 0._rk
        h_pond_new = h_pond

        ! Deals with infiltration and evaporation
        if (lyr_n == 1) then
            pond_scale = 0._rk

            if (h_pond > 0._rk) then
                h_e_pond = h_et0 * (kc_max - kc_b) * few ! Uses all of the "evaporation power of the atmosphere" that is not used for transpiration.
                                                         ! (this is equal to using evaporate() with kr = 1) [using fc would be clearer but if pond is present few = fc]
                                                         ! todo: consider using "h_e = h_et0*kc_max - h_t" instead (make sure this is after h_t calculation)
                h_inf_pond = min(h_pond, k_sat * (1._rk + h_pond/soil_db(s_id)%thickness(1))) ! infiltration increases with ponding depth following a simplified darcy equation approach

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
        else
            h_t = 0._rk
        end if

        ! Deals with percolation (out of the layer)
        ! contrary to v2, percolation is allowed regardless of cap_rise; they are two distinct fluxes.
        ! If the layer was saturated at the beginning of the hour, h_perc_out equals the flux calculated in set_darcy_fluxes()
        if (is_saturated) then
            h_perc_out = min(darcy_q(lyr_n) / fr, h_mean - h_res)
        else
            call percolate(h_mean, s_id, lyr_n, wtable_z, h_perc_out)
            h_perc_out = h_perc_out / fr
        end if
        ! Caps percolation to the next layer's availability
        if (lyr_n < tot_lyrs) then
            h_perc_out = min(h_perc_out, perc_cap_hour / fr)
        end if

        ! Solves the balance equation, updating h_new
        h_new = h_0 - h_t - h_perc_out - h_e + h_inf + h_perc_in + lyr%h_capil_24(hr) ! for layer 1 we have h_perc_in == 0 and for layers >1 we have h_e == h_inf == 0

        ! Ensures mass balance is conserved if the calculated humidity is above saturation or below residual humidity
        if (h_new > h_sat .or. h_new < h_res) then
            call fix_out_of_bounds_h(lyr_n, h_new, h_sat, h_res, h_perc_out, h_t, h_e, h_inf, h_pond_new, surplus)
        end if

        ! Checks whether the difference with the previous iteration is low enough - if so, stable state has been reached
        if (abs(h_new - h_old) <= pars%h_converg) then
            is_stable = .true.

            ! debug print
            if (is_control_cell(cell) .and. arg%verbose .and. surplus > 0._rk) then
                call logw("Surplus of"//ftop(surplus)//" mm. Relevant variables: &
                & h_0="//ftop(h_0)//", h_t="//ftop(h_t)//", h_perc_out="//ftop(h_perc_out)//", h_e="//ftop(h_e)//&
                & ", h_inf="//ftop(h_inf)//", h_perc_in="//ftop(h_perc_in)//", cap_rise="//ftop(lyr%h_capil_24(hr))//&
                & ", perc_cap_hour="//ftop(perc_cap_hour)//", h_new="//ftop(h_new)//".", date, cell, lyr_n, hr)
            end if

            exit
        else
            if (arg%verbose) then
                call print_iterations_log(i, h_new, h_old, h_0, h_perc_out, h_t, h_e, h_inf_pond, h_surf_net, date)
            end if

            ! Preparations for the next iteration
            h_mean = ((h_old + h_new)/2._rk + h_mean)/2._rk
            h_mean = max(h_res, min(h_sat, h_mean)) ! keeps h_mean within physical bounds
            h_old = h_new
        end if
    end do

    ! update state
    if (lyr_n == 1) then
        h_pond = h_pond_new
    end if
    lyr%h_ = max(h_res, min(h_sat, h_new)) ! ensures final value is within physical bounds
end subroutine iterate_lyr_balance

subroutine fix_out_of_bounds_h(lyr_n, h_new, h_sat, h_res, h_perc_out, h_t, h_e, h_inf, h_pond_new, surplus)
    integer, intent(in) :: lyr_n
    real(rk), intent(in) :: h_sat, h_res
    real(rk), intent(inout) :: h_new, h_perc_out, h_t, h_e, h_inf, h_pond_new
    real(rk), intent(out) :: surplus

    real(rk) :: deficit, over, reduc

    surplus = 0._rk

    ! --------- Above saturation ----------
    if (h_new > h_sat) then
        over = h_new - h_sat

        if (lyr_n == 1) then
            ! Prefer fixing by reducing infiltration (keeps outputs consistent)
            reduc = min(over, max(0._rk, h_inf))
            h_inf      = h_inf - reduc
            h_pond_new = h_pond_new + reduc

            over = over - reduc
            ! If still over (should be rare), fall back to "surplus" (caller can pond it)
            if (over > 0._rk) then
                surplus = over
            end if
        else
            ! Deeper layers shouldn't exceed sat if your caps are correct.
            ! Keep surplus for now (can still push up), but this should become a diagnostic later.
            surplus = over
        end if

    end if

    ! --------- Below residual ----------
    if (h_new < h_res) then
        deficit = h_res - h_new
        if (lyr_n == 1) then
            call redistribute_fluxes(deficit, h_perc_out, h_t, h_e)
        else
            call redistribute_fluxes(deficit, h_perc_out, h_t)
        end if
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

! triggers once at the beginning of the day if there is ponding. Decides how much to drain based on decision table and/or slope and max pond height
! todo: consider splitting this into two subroutines: one for farmer decision-based drainage, and one for drainage based on slope and max pond height
!       The first one should be called at the beginning of the day; the second at the end or during the hourly loop
!       But: decision table weir height should be able to affect the max pond height used in the second part... so maybe keeping them together is better after all
subroutine drain_pond(slope, cell_area, h_pond, h_drain,                            &!<--actual input/outputs
                     & dtbl_args, cell, date, c_id, s_id, irr_method, et_frac, p_raw)!<--needed for consult_decision_table()
    real(rk), intent(in) :: slope, p_raw, cell_area, dtbl_args(:)
    integer, intent(in) :: cell, c_id, s_id, irr_method
    real(rk), dimension(:), intent(in) :: et_frac
    character(len=10), intent(in) :: date
    real(rk), intent(inout) :: h_pond
    real(rk), intent(out) :: h_drain

    logical :: weir_is_open
    real(rk) :: weir_height, h_drain_cap, h_pond_max, cell_side_length, spill_distance, h_dz, h_edge, h_spill
    h_drain = 0._rk

    ! use irr_method's specific h_pond_max, if defined; otherwise use global value
    h_pond_max = merge(irr_db(irr_method)%h_pond_max, pars%h_pond_max, irr_db(irr_method)%h_pond_max /= no_value)

    call consult_decision_table('drain_pond', dtbl_args, cell, date,                                     &
                                weir_is_open, out1=weir_height, out2=h_drain_cap,                        &
                                c_id=c_id, s_id=s_id, irr_method=irr_method, et_frac=et_frac, p_raw=p_raw)

    if (weir_is_open) then
        if (weir_height < 0._rk .or. weir_height == no_value .or. weir_height > h_pond_max) then
            call loge("Weir height specified in decision table ("//ftop(weir_height)//" mm) is invalid."//&
                     & "It must be between 0 and "//ftop(h_pond_max)//" mm. Double-check your decision table.", date, cell)
        end if
        h_pond_max = weir_height
    end if

    if (h_pond_max <= 0._rk) then ! No storage allowed: drain everything (or up to cap)
        h_drain = h_pond
        if (h_drain_cap /= no_value) h_drain = min(h_drain, h_drain_cap)
        h_drain = min(h_drain, h_pond)
        h_pond = h_pond - h_drain
        return
    end if

    ! --------------------todo: double-check the geometry logic here----------------------
    ! Assumes that the cell is squared and the slope is orthogonal to one side of the cell (pretty big assumption!)
    cell_side_length = sqrt(cell_area)
    spill_distance = 0.5_rk * cell_side_length !or: min(0.5_rk * cell_side_length, pars%spill_length_m)
    ! Note: using 0.5*cell_side_length, drainage becomes strongly grid-size dependent.
    ! Future: consider capping it by a physical micro-scale (bund spacing / furrow spacing / roughness scale) represented by pars%spill_length_m

    ! Vertical drop from center to spill edge [mm]
    h_dz = slope * spill_distance * 1000._rk

    ! Depth at the downslope edge (since ground is lower there) [mm]
    h_edge = h_pond + h_dz

    ! How much must leave instantly to bring edge back to the lip [mm]
    h_spill = max(0._rk, h_edge - h_pond_max)
    ! ------------------------------------------------------------------------------------

    h_drain = min(h_spill, h_pond)

    if (h_drain_cap /= no_value) h_drain = min(h_drain, h_drain_cap)

    h_pond = h_pond - h_drain
end subroutine drain_pond

subroutine check_saturation_status(lyr, s_id, wtable_z, is_saturated)
    type(soil_layer_status), intent(in) :: lyr(:)
    integer, intent(in) :: s_id
    real(rk), intent(in) :: wtable_z
    logical, intent(out) :: is_saturated(size(lyr))

    integer :: i
    real(rk) :: h_sat, h_fc
    logical :: is_submerged

    do i = 1, size(lyr)
        h_sat = soil_db(s_id)%t_sat(i) * soil_db(s_id)%thickness(i)
        h_fc = soil_db(s_id)%t_fc(i) * soil_db(s_id)%thickness(i)
        is_submerged = .false.
        if (wtable_z * 1000._rk <= lyr_depth_mm(s_id, i, "top")) is_submerged = .true.
        if (lyr(i)%h_ >= h_sat * 0.99_rk .and. lyr(i)%h_ >= h_fc .or. is_submerged) then ! todo: define an editable tolerance threshold
            is_saturated(i) = .true.
        else
            is_saturated(i) = .false.
        end if
    end do

end subroutine check_saturation_status

! todo: consider doing this once for all layers to improve performance
subroutine calc_percolation_cap(s_id, lyr_n, lyr, wtable_z, darcy_q, perc_cap_hour)
    integer, intent(in) :: s_id, lyr_n
    type(soil_layer_status), intent(in) :: lyr(:)
    real(rk), intent(in) :: wtable_z              ! m
    real(rk), intent(in) :: darcy_q(:)            ! mm/h
    real(rk), intent(out) :: perc_cap_hour        ! mm

    integer :: n_lyrs, next
    real(rk) :: h_sat_next, h_next, free_next
    real(rk) :: perc_max_next
    real(rk) :: next_bottom_mm, next_top_mm

    n_lyrs = size(lyr)
    perc_cap_hour = huge(1._rk)    ! no cap by default

    if (lyr_n >= n_lyrs) return    ! deepest layer: no "next" layer cap

    next = lyr_n + 1

    ! free storage in next layer (mm)
    h_sat_next = soil_db(s_id)%t_sat(next) * soil_db(s_id)%thickness(next)
    h_next     = lyr(next)%h_
    free_next  = max(0._rk, h_sat_next - h_next)

    ! Potential percolation of next layer (mm/h)
    if (darcy_q(next) /= no_value) then
        perc_max_next = darcy_q(next)
    else
        perc_max_next = soil_db(s_id)%k_sat(next)

        ! if the water table is above the bottom of the next layer, percolation is 0
        next_bottom_mm = lyr_depth_mm(s_id, next, "bottom")
        next_top_mm = lyr_depth_mm(s_id, next, "top")
        if (wtable_z * 1000._rk <= next_bottom_mm .and. wtable_z * 1000._rk > next_top_mm) then
            perc_max_next = 0._rk
        end if
    end if

    perc_cap_hour = free_next + perc_max_next
end subroutine calc_percolation_cap

subroutine push_up_excess_water(surplus, h_pond, lyr_n, s_id, lyr, date, cell, hr)
    real(rk), intent(inout) :: surplus, h_pond
    integer, intent(in) :: lyr_n, s_id, cell, hr
    character(len=10), intent(in) :: date
    type(soil_layer_status), intent(inout) :: lyr(:)

    integer :: dest_lyr
    real(rk) :: h_sat, h_available

    do dest_lyr = lyr_n-1, 1, -1
        h_sat = soil_db(s_id)%t_sat(dest_lyr) * soil_db(s_id)%thickness(dest_lyr)
        h_available = h_sat - lyr(dest_lyr)%h_

        if (h_available > 0._rk) then
            if (surplus <= h_available) then
                lyr(dest_lyr)%h_ = lyr(dest_lyr)%h_ + surplus
                surplus = 0._rk
            else
                lyr(dest_lyr)%h_ = h_sat
                surplus = surplus - h_available
            end if
        end if

        if (surplus == 0._rk) exit

        if (surplus >= 0.05_rk .and. is_control_cell(cell)) then
            call logw("excess water from layer"//itop(lyr_n)//"couldn't fit into layer"//itop(dest_lyr)//"."// &
                    &" Pushing"//ftop(surplus)//"mm upwards.", date, cell, hour=hr)
        end if
    end do

    ! If we still have surplus after trying all layers, it becomes ponding
    if (surplus > 0._rk) then
        h_pond = h_pond + surplus
        surplus = 0._rk
    end if

end subroutine push_up_excess_water

end module mod_solve_balance