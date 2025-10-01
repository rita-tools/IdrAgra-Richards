module mod_solve_balance
use mod_databases, only: soil_db, crop_db, irr_db
use mod_stray_types, only: soil_layer_status
use mod_settings, only: pars, arg
use mod_utility, only: rk, no_value, itop, ftop, proportion, pause_and_stop
use mod_et, only: distribute_et, evaporate, evaporate_pond, get_wet_fraction, &
                & get_exposed_fraction, adjust_p, fao56_eq72, calculate_stress
use mod_runoff, only: get_cn, get_runoff, calc_interception
use mod_percolation, only: percolate
use mod_spacetime, only: to_hourly_et0, to_hourly_rain
use mod_output, only: print_iterations_log
implicit none
private
public :: solve_cell_balance

contains

! solves soil balance for a single cell in a single day
! gets called from mod_sim_loop
subroutine solve_cell_balance(h_rain, h_et0,                                     &!<--weather
                            & c_id, kcb, lai, height, cn_pheno,                  &!<--crop
                            & s_id, h_pond, fw, lyr,                             &!<--soil
                            & h_e_24, h_inf_24, h_runoff,                        &!<--fluxes (actually some other fluxes are in "lyr" todo: eventually clean up)
                            & h_irr, slope, irr_method, date, cell, kc_max, p_raw)!<--other
    real(rk), intent(in) :: h_rain, h_et0, kcb, lai, height, slope, cn_pheno, kc_max, p_raw
    integer, intent(in) :: c_id, s_id, irr_method, cell
    real(rk), intent(inout) :: h_pond, fw
    type(soil_layer_status), intent(inout) :: lyr(:)
    real(rk), dimension(24), intent(inout) :: h_inf_24, h_e_24
    character(len=10), intent(in) :: date
    real(rk), intent(out) :: h_irr, h_runoff

    real(rk), dimension(24) :: h_et0_24, h_irr_24, h_rain_24
    integer :: lyr_n, hr
    real(rk) :: fe, cn, h_next_lyr, h_intercept, few, h_rain_net, h_irr_net
    real(rk) :: h_rain_ground, h_irr_above, h_irr_ground, p_above, p_below

    ! ########## Daily part ##########

    ! Updates exposed and wetted fractions of soil surface
    fe = get_exposed_fraction(kc_max, kcb, height)
    fw = get_wet_fraction(fw, h_pond, h_rain, h_irr, irr_method)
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
    h_runoff = get_runoff(cn, h_rain_ground) ! Currently, runoff is not calculated for below-canopy irrigation. Todo: implement in a way that is reasonable
    h_rain_net = h_rain_ground - h_runoff * proportion(h_rain_ground, h_irr_ground)
    h_irr_net = h_irr_ground - h_runoff * proportion(h_irr_ground, h_rain_ground)

    ! Spreads daily values into hourly ones
    h_irr_24 = h_irr_net * irr_db(irr_method)%irr_hours
    h_rain_24 = to_hourly_rain(h_rain_net)
    h_et0_24 = to_hourly_et0(h_et0)

    ! ########## Hourly part ##########
    hour_by_hour: do hr = 1, 24

        ! percolation from above for this hour; reset at top layer
        p_below = 0._rk

        layer_by_layer: do lyr_n = 1, size(lyr)

            p_above = p_below

            ! If this isn't the last layer, access the next layer's moisture (used to limit percolation)
            if (lyr_n < size(lyr)) then
                h_next_lyr = lyr(lyr_n+1)%h_
            else
                h_next_lyr = no_value
            end if

            call solve_layer_balance( hr, lyr_n, h_rain_24(hr), h_et0_24(hr), kcb, few, s_id, date, cell, &
                                    & h_pond, lyr(lyr_n), kc_max, p_raw,                           &
                                    & h_e_24(hr), h_inf_24(hr), h_irr_24(hr), h_next_lyr,          &
                                    & p_above, p_below                                             )  ! IN: p_above from previous layer; OUT: percolation to below

        end do layer_by_layer

    end do hour_by_hour
end subroutine solve_cell_balance

! Solves balance for a single layer in a single hour
subroutine solve_layer_balance (hr, lyr_n, h_rain, h_et0, kcb, few, s_id, date, cell, h_pond, lyr, kc_max, p_raw, &
                               & h_e, h_inf, h_irr, h_next_lyr, h_perc_from_above, h_perc_to_below)
    real(rk), intent(in)    :: h_rain, h_et0, kcb, kc_max, p_raw, few, h_next_lyr, h_irr
    integer,  intent(in)    :: s_id, lyr_n, hr, cell
    character(len=10), intent(in) :: date
    real(rk), intent(inout) :: h_pond
    real(rk), intent(inout) :: h_e, h_inf         ! <— inout so deeper layers don't clobber hour totals
    type(soil_layer_status), intent(inout) :: lyr
    real(rk), intent(in)    :: h_perc_from_above  ! percolation arriving to this layer this hour
    real(rk), intent(out)   :: h_perc_to_below    ! percolation leaving this layer this hour

    logical :: converged
    integer :: k, sub_steps
    real(rk) :: e_k, t_k, p_k, infpond_k
    real(rk) :: e_sum, t_sum, p_sum, infpond_sum
    real(rk) :: h_pond_loc, h_t, h_inf_pond

    ! === Main hour attempt ===
    call one_iterative_step( 1._rk, 1._rk, h_rain, h_irr, h_et0,                     &
                             lyr_n, s_id, date, cell, kc_max, p_raw, few, lyr, kcb,  &
                             h_next_lyr, h_perc_from_above, h_pond,                   &
                             e_k, h_t, p_k, h_inf_pond, converged )

    if (.not. converged) then
        ! === Fallback: two half-steps ===
        sub_steps   = 2
        e_sum=0._rk; t_sum=0._rk; p_sum=0._rk; infpond_sum=0._rk
        h_pond_loc  = h_pond

        do k = 1, sub_steps
            call one_iterative_step( 1._rk/sub_steps, 1._rk/sub_steps, h_rain/sub_steps, h_irr/sub_steps, h_et0/sub_steps, &
                                     lyr_n, s_id, date, cell, kc_max, p_raw, few, lyr, kcb,                               &
                                     h_next_lyr, h_perc_from_above, h_pond_loc,                                           &
                                     e_k, t_k, p_k, infpond_k, converged )
            e_sum       = e_sum       + e_k
            t_sum       = t_sum       + t_k
            p_sum       = p_sum       + p_k
            infpond_sum = infpond_sum + infpond_k
        end do

        e_k        = e_sum
        h_t        = t_sum
        p_k        = p_sum
        h_inf_pond = infpond_sum
        h_pond     = h_pond_loc
    end if

    ! Publish percolation to next layer
    h_perc_to_below = p_k

    ! Finalize hour bookkeeping (only layer 1 sets these hour totals)
    if (lyr_n == 1) then
        h_e   = e_k
        h_inf = merge(h_inf_pond, h_rain + h_irr, h_inf_pond > 0._rk)
    end if

    ! Store hourly diagnostics
    lyr%h_t_24(hr)    = h_t
    lyr%h_perc_24(hr) = p_k
end subroutine solve_layer_balance

subroutine one_iterative_step(dt_scale, ksat_scale, rain_in, irr_in, et0_in, &
                              lyr_n, s_id, date, cell, kc_max, p_raw, few, lyr, kcb, &
                              h_next_lyr, h_perc_from_above, h_pond,                &
                              h_e, h_t, h_perc_out, h_inf_from_pond, converged)
    type(soil_layer_status), intent(inout) :: lyr
    real(rk), intent(in)    :: dt_scale, ksat_scale, rain_in, irr_in, et0_in, kc_max, p_raw, few, h_next_lyr, kcb
    integer,  intent(in)    :: lyr_n, s_id, cell
    character(len=10), intent(in) :: date
    real(rk), intent(in)    :: h_perc_from_above
    real(rk), intent(inout) :: h_pond
    real(rk), intent(out)   :: h_e, h_t, h_perc_out, h_inf_from_pond
    logical,  intent(out)   :: converged

    integer  :: i
    real(rk) :: h_sat, h_wp, h_res, ksat_loc, eps
    real(rk) :: h0, h_old, h_new, h_before_it
    real(rk) :: h_est, h_mean, h_inputs_raw, h_inputs_eff, cap_this_hour, infil_cap
    real(rk) :: h_free_next_lyr, k_stress
    real(rk) :: deficit, giveback

    h_sat     = soil_db(s_id)%t_sat(lyr_n) * soil_db(s_id)%thickness(lyr_n)
    h_wp      = soil_db(s_id)%t_wp(lyr_n)  * soil_db(s_id)%thickness(lyr_n)
    h_res     = soil_db(s_id)%t_res(lyr_n) * soil_db(s_id)%thickness(lyr_n)
    ksat_loc  = soil_db(s_id)%k_sat(lyr_n) * ksat_scale
    eps       = 1.0e-6_rk

    h_e = 0._rk; h_t = 0._rk; h_perc_out = 0._rk; h_inf_from_pond = 0._rk

    h0 = lyr%h_
    if (lyr_n == 1 .and. h_pond > 0._rk) then
        h_before_it = h0                         ! rain/irr go to pond; infiltration from pond handled below
    else if (lyr_n == 1) then
        h_before_it = h0 + rain_in + irr_in
    else
        h_before_it = h0 + h_perc_from_above     ! << explicit hand-off from the layer above
    end if

    h_old = h0
    h_new = h0
    converged = .false.

    do i = 1, max(1, pars%n_iterations)
        ! ---- robust mean (capped inputs) ----
        h_est = 0.25_rk*(h_new + h_old) + 0.5_rk*h0
        if (lyr_n == 1) then
            if (h_pond > 0._rk) then
                h_inputs_raw = 0._rk
            else
                h_inputs_raw = rain_in + irr_in
            end if
        else
            h_inputs_raw = h_perc_from_above
        end if
        infil_cap     = ksat_loc * dt_scale
        cap_this_hour = max(0._rk, h_sat - h_est) + infil_cap
        h_inputs_eff  = min(h_inputs_raw, cap_this_hour)
        h_mean        = 0.25_rk*(h_new + h_old) + 0.5_rk*(h0 + 0.5_rk*h_inputs_eff)
        h_mean        = min(h_sat - eps, max(h_res, h_mean))
        ! -------------------------------------

        ! fluxes from h_mean
        if (lyr_n == 1) then
            if (h_pond > 0._rk) then
                h_e = evaporate_pond(et0_in)
                h_inf_from_pond = min( h_pond, h_sat - h_mean, soil_db(s_id)%k_sat(1) * dt_scale )
            else
                h_e = evaporate(kcb, h_mean, few, s_id, kc_max, et0_in)
            end if
        end if

        if (lyr%k_expl > 0._rk) then
            k_stress = calculate_stress(h_mean, lyr%k_expl, s_id, lyr_n, p_raw)
            h_t = et0_in * lyr%et_frac * k_stress * kcb
            if (lyr_n == 1) h_t = 0._rk ! todo remove, for testing only
        else
            h_t = 0._rk
        end if

        h_perc_out = percolate(h_mean, s_id, lyr_n) * dt_scale
        if (h_next_lyr /= no_value) then
            h_free_next_lyr = soil_db(s_id)%t_sat(lyr_n+1) * soil_db(s_id)%thickness(lyr_n+1) - h_next_lyr
            h_perc_out = min(h_perc_out, max(0._rk, h_free_next_lyr))
        end if

        ! balance
        if (lyr_n == 1) then
            h_new = h_before_it - h_t - h_perc_out - h_e + h_inf_from_pond
        else
            h_new = h_before_it - h_t - h_perc_out
        end if

        ! enforce residual lower bound (mass-conserving)
        if (h_new < h_res) then
            deficit     = h_res - h_new
            giveback    = min(deficit, h_perc_out)
            h_perc_out  = h_perc_out - giveback
            h_new       = h_new      + giveback
            if (h_new < h_res) h_new = h_res
        end if

        if (abs(h_new - h_old) <= pars%h_converg) then
            converged = .true.; exit
        else
            if (arg%verbose) call print_iterations_log(i, h_new, h_old, h0, h_perc_out, h_t, h_e, h_inf_from_pond, rain_in, date)
            h_old = h_new
        end if
    end do

    ! pond > sat handling
    if (h_new > h_sat) then
        if (lyr_n == 1) then
            h_pond = h_pond + (h_new - h_sat)
            h_new  = h_sat
        else
            print *, date, " - Layer", itop(lyr_n), "in cell", itop(cell), "exceeded saturation by ", ftop(h_new - h_sat), "mm."
            call pause_and_stop
        end if
    end if

    ! update state
    if (lyr_n == 1) h_pond = h_pond - h_inf_from_pond
    lyr%h_ = h_new
end subroutine one_iterative_step

end module mod_solve_balance

!###################################################

! Dealing with hourly data
    ! 1. inizializzare l'array "h_rain" (normalmente griglia giorni/cella) mettendo in ogni campo un array 1d con 24 valori,
    ! , passandoli tutti alla subroutine del bilancio. Se options%hourly_data == .false., gli array vengono allocati a 1 valore anzichè 24
    ! Si potrebbe prevedere switch per ogni variabile meteo, e.g. se solo rain è in formato orario
    ! 2. ????
!------
    ! ALTERNATIVA - chiama la conversione 1-->24 in mod_sim_loop, dentro a una subroutine chiamata tramite un'interfaccia con function overloading
        ! in questo modo la funzione di bilancio riceve come argomento sempre un array (di 24 valori?)
!    if (options%hourly_data) then   ! options%hourly_data is a logical variable that is set to .true. if the input data is hourly
!        h_et0 = h_et0
!        h_rain = h_rain
!    else
!        h_rain24 = to_hourly_rain(h_rain)
!        h_et024 = to_hourly_et0(h_et0)
!    end if

!###################################################