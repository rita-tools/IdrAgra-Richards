module mod_solve_balance
use mod_initialization, only: soil_layer_status, options, soil_db, crop_db
use mod_utility, only: rk
use mod_et, only: distribute_et, calculate_stress, evaporate, evaporate_pond, get_wet_fraction, fao56_eq72, get_exposed_fraction
use mod_runoff, only: infiltrate, get_cn
use mod_percolation, only: percolate
implicit none
private
public :: solve_cell_balance

contains

! solves soil balance for a single cell in a single day
! gets called from mod_sim_loop
subroutine solve_cell_balance(                                     &
    &    h_rain, hum_min, wind, h_forecast,                        &!<--weather
    &    c_id, h_et0, root_z, kcb, lai, height,                    &!<--crop
    &    s_id, h_pond, fw, lyr, h_e_day, h_inf_day,                &!<--soil
    &    h_irr_day, slope, irr_method, cn_input_pheno                      )!<--other
    real(rk), intent(in) :: h_rain, h_et0, root_z, kcb, lai, hum_min, height, wind, h_forecast, slope
    integer, intent(in) :: c_id, s_id, irr_method, cn_input_pheno
    real(rk), intent(inout) :: h_pond, fw
    type(soil_layer_status), intent(inout) :: lyr(:)
    real, dimension(24), intent(inout) :: h_irr_day, h_inf_day, h_e_day

    real(rk), dimension(24) :: h_et024
    real(rk), dimension(24) :: h_rain24
    integer :: lyr_n, hr, i
    real(rk) :: kc_max, tot_et, fe, cn

    h_rain24 = to_hourly_rain(h_rain)
    h_et024 = to_hourly_et0(h_et0)

    ! daily part: calculates a few things at a daily time-step
    call distribute_et(root_z, c_id, s_id, lyr) ! sets lyr%k_expl and lyr%et_frac for each layer
    kc_max = fao56_eq72(wind, hum_min, height, kcb)
    fe = get_exposed_fraction(kc_max, kcb, height)
    fw = get_wet_fraction(fw, h_pond, h_rain, sum(h_irr_day), irr_method) ! while a hourly estimate would be more precise, updating daily is consistent with FAO56
    cn = get_cn(s_id, c_id, lai, slope, lyr(1)%h_, cn_input_pheno)

    hour_by_hour: do hr = 1, 24
    tot_et = sum([(lyr(i)%h_t_day, i=1,size(lyr))]) + sum(h_e_day) ! last 24 hours t + e. Used in calculate_stress()

        layer_by_layer: do lyr_n = 1, size(lyr)
            call solve_layer_balance (hr, lyr_n, h_rain24(hr), h_et024(hr), kcb, fw, s_id, &
            & h_pond, lyr(lyr_n), kc_max, tot_et, h_e_day(hr), h_inf_day(hr), h_irr_day(hr), fe, c_id) ! todo order arguments properly
        end do layer_by_layer
    end do hour_by_hour
end subroutine solve_cell_balance

subroutine solve_layer_balance (hr, lyr_n, h_rain, h_et0, kcb, fw, s_id, h_pond, lyr, kc_max, tot_et, & 
                               & h_e, h_inf, h_irr, fe, c_id)
    real(rk), intent(in) :: h_rain, h_et0, kcb, kc_max, tot_et, fe
    integer, intent(in) :: c_id, s_id, lyr_n, hr
    real(rk), intent(inout) :: h_pond, h_inf, h_e, h_irr, fw
    type(soil_layer_status), intent(inout) :: lyr
    integer :: i
    real(rk) :: k_stress, h_t
    real(rk), save :: h_perc  ! "save" attribute allows to pass h_perc to next layer

    if (lyr_n /= 1) lyr%h_ = lyr%h_ + h_perc ! adds percolation from the previous layer

    do i = 1, max(options%n_iterations, 1) ! todo: implement loop (now only works when n_iterations=1)
        if (lyr_n == 1) then    ! deals with ponding, infiltration, evaporation
            h_perc = 0.0
            if (h_pond > 0) then
                h_pond = h_pond + h_rain
                h_e = evaporate_pond(h_et0)
                h_inf = min(soil_db(s_id)%k_sat(1), h_pond)
                if (h_inf < soil_db(s_id)%k_sat(1)) then
                    h_inf = h_inf + infiltrate(h_rain, soil_db(s_id)%k_sat(1), h_inf)
                end if
                h_pond = h_pond - h_inf
            else
                h_e = evaporate(kcb, lyr%h_, fe, fw, s_id, kc_max, h_et0)
                h_inf = infiltrate(h_rain, soil_db(s_id)%k_sat(1))
            end if
        end if
        if (lyr%k_expl > 0) then
            k_stress = calculate_stress(lyr, s_id, c_id, lyr_n, tot_et) 
            h_t = h_et0 * lyr%et_frac * k_stress * kcb      ! From ET0 to actual transpiration
        else
            h_t = 0
        end if
        h_perc = percolate(lyr%h_, s_id, lyr_n) ! todo: percolation should also be influeced by the next layer's t_.
        h_irr = 0.0

        lyr%h_ = lyr%h_ - h_t - h_perc
        if (lyr_n == 1) lyr%h_ = lyr%h_ + h_inf + h_irr - h_e ! only in the first layer
    end do
    lyr%h_t_day(hr) = h_t
    lyr%h_perc_day(hr) = h_perc
end subroutine solve_layer_balance

function to_hourly_et0(h_et0) result(h_et0_24)
    real(rk), intent(in) :: h_et0
    real(rk), dimension(24) :: h_et0_24
    h_et0_24 = h_et0 / 24  ! todo: use a curve
end function to_hourly_et0

function to_hourly_rain(h_rain) result(h_rain_24)
    real(rk), intent(in) :: h_rain
    real(rk), dimension(24) :: h_rain_24
    h_rain_24 = h_rain / 24
end function to_hourly_rain

end module mod_solve_balance

!###################################################

! Dealing with hourly data
    ! 1. inizializzare l'array "h_rain" (normalmente griglia giorni/cella) mettendo in ogni campo un array 1d con 24 valori,
    ! , passandoli tutti alla subroutine del bilancio. Se options%hourly_data == .false., gli array vengono allocati a 1 valore anzichè 24
    ! Si potrebbe prevedere switch per ogni variabile meteo, e.g. se solo rain è in formato orario
    ! 2. ????
!------
    ! converts rain and et0 data to hourly if they are not already
    ! ALTERNATIVA - SPOSTA A PRIMA DELLA CHIAMATA DI QUESTA FUNZIONE, dentro a una subroutine chiamata tramite un'interfaccia con function overloading
        ! in questo modo la funzione di bilancio riceve come argomento sempre un array (di 24 valori?)
!    if (options%hourly_data) then   ! options%hourly_data is a logical variable that is set to .true. if the input data is hourly
!        h_et0 = h_et0
!        h_rain = h_rain
!    else
!        h_rain24 = to_hourly_rain(h_rain)
!        h_et024 = to_hourly_et0(h_et0)
!    end if

!###################################################