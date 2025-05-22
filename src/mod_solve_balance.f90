module mod_solve_balance
use mod_initialization, only: soil_layer_status, options, soil_db, crop_db, io_units
use mod_utility, only: rk, no_value, itoa, ftoa
use mod_et, only: distribute_et, calculate_stress, evaporate, evaporate_pond, get_wet_fraction, fao56_eq72 &
                & , get_exposed_fraction, adjust_p
use mod_runoff, only: get_cn, get_runoff, calc_interception
use mod_percolation, only: percolate
use mod_spacetime, only: to_hourly_et0, to_hourly_rain
use mod_irrigation, only: calculate_daily_irrigation
implicit none
private
public :: solve_cell_balance

contains

! solves soil balance for a single cell in a single day
! gets called from mod_sim_loop
subroutine solve_cell_balance(                                     &
    &    h_rain, hum_min, wind, h_forecast,                        &!<--weather
    &    c_id, h_et0, root_z, kcb, lai, height,                    &!<--crop   todo: do we assume that kcb is valid in our climate? Or should we adjust it using FAO 56 eq. 70? If so, should we do it on a daily, yearly or multi-year basis?
    &    s_id, h_pond, fw, lyr, h_e_day, h_inf_day,                &!<--soil
    &    h_irr_day, slope, irr_method, cn_input_pheno, date, cell  )!<--other
    real(rk), intent(in) :: h_rain, h_et0, root_z, kcb, lai, hum_min, height, wind, h_forecast, slope
    integer, intent(in) :: c_id, s_id, irr_method, cn_input_pheno, cell
    real(rk), intent(inout) :: h_pond, fw
    type(soil_layer_status), intent(inout) :: lyr(:)
    real(rk), dimension(24), intent(inout) :: h_irr_day, h_inf_day, h_e_day
    character(len=10), intent(in) :: date

    real(rk), dimension(24) :: h_et024
    real(rk), dimension(24) :: h_inf24
    integer :: lyr_n, hr
    real(rk) :: kc_max, fe, cn, h_runoff, h_inf, h_next_lyr, h_intercept, h_eff_rain, dummy_please_remove, few, p_raw
    dummy_please_remove = h_forecast

    ! daily part: calculates a few things at a daily time-step

    call distribute_et(root_z, c_id, s_id, date, cell, lyr) ! updates lyr%k_expl and lyr%et_frac for each layer
    kc_max = fao56_eq72(wind, hum_min, height, kcb)
    fe = get_exposed_fraction(kc_max, kcb, height)
    fw = get_wet_fraction(fw, h_pond, h_rain, sum(h_irr_day), irr_method) ! while a hourly estimate would be more precise, updating daily is consistent with FAO56.
                                                                          ! todo: consider passing h_eff_rain instead of h_rain.
    few = min(fe, fw) ! FAO56 eq. 75
    p_raw = adjust_p(h_et0, kc_max, kcb, c_id, few)
    if (options%sim_mode /= 0) then 
        h_irr_day = calculate_daily_irrigation(irr_method, lyr, date, s_id, p_raw)
    else 
        h_irr_day = 0
    end if
    h_intercept = calc_interception(h_rain, lai, c_id)
    h_eff_rain = h_rain - h_intercept
    cn = get_cn(s_id, c_id, lai, slope, lyr(1)%h_, cn_input_pheno)
    h_runoff = get_runoff(cn, h_rain)
    if (h_runoff > h_eff_rain) h_runoff = h_eff_rain
    h_inf = h_eff_rain - h_runoff
    h_inf24 = to_hourly_rain(h_inf)

    h_et024 = to_hourly_et0(h_et0)
    hour_by_hour: do hr = 1, 24

        layer_by_layer: do lyr_n = 1, size(lyr)
            h_next_lyr = merge(lyr(lyr_n+1)%h_, no_value, lyr_n < size(lyr)) ! Next layer's moisture, if it exists
            call solve_layer_balance (hr, lyr_n, h_inf24(hr), h_et024(hr), kcb, few, s_id, date, cell, h_runoff, &
            & h_pond, lyr(lyr_n), kc_max, p_raw, h_e_day(hr), h_inf_day(hr), h_irr_day(hr), h_next_lyr) ! todo order arguments properly
        end do layer_by_layer

    end do hour_by_hour
end subroutine solve_cell_balance

subroutine solve_layer_balance (hr, lyr_n, h_rain, h_et0, kcb, few, s_id, date, cell, h_runoff, h_pond, lyr, kc_max, p_raw, & 
                               & h_e, h_inf, h_irr, h_next_lyr)
    real(rk), intent(in) :: h_rain, h_et0, kcb, kc_max, p_raw, few, h_next_lyr
    integer, intent(in) :: s_id, lyr_n, hr, cell
    character(len=10), intent(in) :: date
    real(rk), intent(inout) :: h_pond, h_irr, h_runoff
    real(rk), intent(out) :: h_inf, h_e
    type(soil_layer_status), intent(inout) :: lyr

    integer :: i
    real(rk) :: k_stress, h_t, h_og, h_old, h_new, h_, h_free_next_lyr, h_inf_pond, h_sat, h_before_it
    real(rk), save :: h_perc  ! "save" attribute allows to pass h_perc to next layer
    h_sat = soil_db(s_id)%t_sat(lyr_n) * soil_db(s_id)%thickness(lyr_n)

    h_inf_pond = 0.0 ! resets infiltration from pond
    h_og  = lyr%h_                 ! h_ at the end of the previous time-step ("original").
    h_before_it = lyr%h_           ! Similar to h_og, but already includes infiltration and percolation from the previous layer.
                                   ! todo: find a way to avoid this variable, its messy

    ! Non-iterative part: adds incoming water to the layer
    ! todo: inconsistently, infiltration from rain is added immediatly (its calculated daily and divided by 24),
    ! , but infiltration from pond is calculated in the iterative part. This is not necessarily a problem, but makes for unclear code.
    if (lyr_n == 1 .and. h_pond > 0) then
        h_pond = h_pond + h_rain + h_irr
        h_perc = 0.0 ! resets percolation (actually redundant except for the very first call, but clearer)
    else if (lyr_n == 1) then
        h_before_it = lyr%h_ + h_rain + h_irr ! This potentially causes moisture in the first layer to exceed saturation.
                                      ! This happens because CN is adjusted for moisture only at the beginning of the day.
                                      ! Even then, CN adjustment limits the % of rain that infiltrates, not the total amount, 
                                      ! , meaning that a very high precipitation would still cause h_ to exceed saturation.
                                      ! I think its reasonable to assume any excess to be lost to runoff. This is done after the iterative part.
    else
        h_before_it = lyr%h_ + h_perc ! adds percolation from the previous layer
    end if

    ! Iterative part: here are all processes that depend on soil moisture

    h_old = lyr%h_                 ! h_ obtained two iterations ago
    h_new = lyr%h_                 ! h_ obtained after last iteration
    h_    = lyr%h_                 ! calculated after each iteration as ((h_new + h_old) / 2.0 + h_og) / 2.0
                                   ! Balance components (e, t, perc, inf_pond) are calculated using this value,
                                   ! , which represents the average moisture throughout the hour.
    do i = 1, max(1, options%n_iterations) ! max(1,) assures the compiler that at least one iteration is done, avoiding [-Wmaybe-uninitialized] warnings.
        if (lyr_n == 1) then    ! deals with ponding, infiltration, evaporation
            if (h_pond > 0) then
                print *, date, " - pond is present in cell", itoa(cell), "at hour", itoa(hr), "with", ftoa(h_pond), "mm" ! for testing
                h_e = evaporate_pond(h_et0)
                h_inf_pond = min(h_pond, h_sat-h_, soil_db(s_id)%k_sat(1))
            else
                h_e = evaporate(kcb, lyr%h_, few, s_id, kc_max, h_et0)
            end if
        end if
        if (lyr%k_expl > 0) then
            k_stress = calculate_stress(lyr%h_, lyr%k_expl, s_id, lyr_n, p_raw)
            h_t = h_et0 * lyr%et_frac * k_stress * kcb      ! From ET0 to actual transpiration
        else
            h_t = 0
        end if
        h_perc = percolate(lyr%h_, s_id, lyr_n) ! todo: consider reducing h_perc gradually according to h_next_lyr
        if (h_next_lyr /= no_value) then
            h_free_next_lyr = soil_db(s_id)%t_sat(lyr_n+1) * soil_db(s_id)%thickness(lyr_n+1) - h_next_lyr
            h_perc = min(h_perc, h_free_next_lyr) ! limits percolation to the next layer's saturation deficit
        end if
        ! solves balance equation
        if (lyr_n == 1) then
            h_new = h_before_it - h_t - h_perc - h_e + h_inf_pond
        else
            h_new = h_before_it - h_t - h_perc
        end if

        ! checks whether stable-state has been reached
        if (abs(h_new - h_old) > options%h_converg) then
            lyr%h_ = ((h_new + h_old) / 2.0 + h_og) / 2.0 ! todo: what happens if we use lyr%h_ = (h_new + h_old) / 2.0 instead?
                                                          ! It would be incorrect! By including the original value in the mean,
                                                          ! , we are using in calculations a h_ value that is midway between initial state
                                                          ! and the final state, kind of like calculating things midway through the hour.
                                                          ! So, h_og must be included.
                                                          ! Instead, lyr_h = (h_new - h_og) / 2.0 could be considered.
!            write(io_units%iterations_log, & 
!            &'(A,",",I0,",",F10.4,",",F10.4,",",F10.4,",",F10.4,",",F10.4,",",F10.4,",",F10.4,",",F10.4)') &
!            & trim(date), i, h_new, h_old, h_og, h_perc, h_t, h_e, h_inf_pond, h_rain
            if (i == options%n_iterations) print *, date, " - Warning: layer", itoa(lyr_n), "in cell", itoa(cell),              &
                                           & "did not reach stable state after", itoa(i), "iterations at hour", trim(itoa(hr))  &
                                           & , ". Difference between the last two iterations:", ftoa(abs(h_new - h_old)), "mm. "&
                                           & , "Acceptable difference:", ftoa(options%h_converg), "mm."
            h_old = h_new
            ! --> new iteration! (if i < options%n_iterations)
        else
            exit  ! leaves the iteration loop
        end if
    end do

    if (h_new > h_sat) then
        if (lyr_n == 1) then ! only the first layer can (temporarily) exceed saturation
            print *, date, " - Layer", itoa(lyr_n), "in cell", itoa(cell), "exceeded saturation by", &
            & ftoa(h_new - h_sat), "mm. Excess water is temporarily stored as ponding water. This is intended behaviour." ! todo: remove this after testing
            h_pond = h_pond + (h_new - h_sat) ! excess water is stored as ponding water
            h_new = h_sat  ! limits h_ to saturation
        else 
            print *, date, " - Error: layer", itoa(lyr_n), "in cell", itoa(cell), "exceeded saturation by ", &
            & ftoa(h_new - h_sat), "mm. This is not intended behaviour, since water flowing into deep layers should be limited &
            & by saturation. Please investigate the problem within the code. Simulation will terminate"
            stop
        end if
    end if

    if (lyr_n == 1) h_inf = merge(h_inf_pond, h_rain, h_inf_pond > 0.0)
    h_pond = h_pond - h_inf_pond  ! updates ponding water
    lyr%h_ = h_new  ! updates h_ with the last value calculated
    lyr%h_t_day(hr) = h_t
    lyr%h_perc_day(hr) = h_perc

end subroutine solve_layer_balance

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