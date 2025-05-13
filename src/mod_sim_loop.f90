module mod_sim_loop ! todo rename (mod_simulation?)
use mod_initialization, only: options, weather_time_series, crop_time_series, soil_status, io_units, soil_db, cell_info
use mod_spacetime, only: is_leap, get_date_string, update_doy
use mod_solve_balance, only: solve_cell_balance
use mod_utility, only: rk, itoa
implicit none
private
public :: execute_sim_loop
contains

subroutine execute_sim_loop(weather, crop, soil, cell)
    type(weather_time_series), intent(in) :: weather
    type(crop_time_series), intent(in) :: crop
    type(soil_status), intent(inout) :: soil(:)
    type(cell_info), intent(in) :: cell(:)

    integer :: i, j, doy, year
    real(rk) :: h_forecast
    character(len=10) :: date

    doy = options%start_doy
    year = options%start_year

    day_by_day: do i = 1, options%sim_length
        if (doy == 1) print *, "Simulating year", itoa(year)
!       if (doy == 1 .and. year /= options%start_year) then call set_new_year()                                  ! if initialization for first year is before loop
! or:   if (doy == 1 .or. (year == options%start_year .and. doy == options%start_doy)) then call set_new_year()  ! includes initialization for first year

        date = get_date_string(year, doy, options%eu_date)

        cell_by_cell : do j = 1, options%tot_cells
            h_forecast = sum(weather%h_rain(i:min(i + options%fc_days, size(weather%h_rain, 1)), j)) ! sums rain from day i to day i+fc_days. 
                                                                                                     ! min() avoids unexpected behaviour in final days of simulation
            call solve_cell_balance(                                                                                 &
            &    weather%h_rain(i,j), weather%hum_min(i,j), weather%wind(i,j), h_forecast,                           &!<-- weather
            &    crop%id(i,j), crop%et0(i,j), crop%root_z(i,j), crop%kcb(i,j), crop%lai(i,j), crop%height(i,j),      &!<-- crop
            &    cell(j)%soil_id, soil(j)%h_pond, soil(j)%fw, soil(j)%lyr, soil(j)%h_e_day, soil(j)%h_inf_day,       &!<-- soil
            &    soil(j)%h_irr_day, cell(j)%slope, cell(j)%irr_method, crop%cn_input_pheno(i,j), date, j             )!<-- other
        end do cell_by_cell
        call write_daily_outputs(i, date, soil(:), cell, weather)
        call update_doy(doy, year)
    end do day_by_day

end subroutine execute_sim_loop

subroutine write_daily_outputs(dos, date, soil, cell, weather) ! todo: eventually move to mod_outputfiles
    integer, intent(in) :: dos
    character(len=10), intent(in) :: date
    type (weather_time_series), intent(in) :: weather
    type (cell_info), intent(in) :: cell(:)
    type(soil_status), intent(in) :: soil(:)
    real(rk) :: h, pond, perc, irr, inf, e, t, rain
    integer :: i, layer
    character(len=128) :: form1, form2

form1='(I10, 1X, A10, 1X, I10, 1X, I10, 1X, F10.2, 1X, F10.2, 1X, F10.2, 1X, F10.2, 1X, F10.2, 1X, F10.2, 1X, F10.2, 1X, F10.2)'
form2='(I10, 1X, A10, 1X, I10, 1X, I10, 1X, F10.2, 1X, F10.2, 1X, F10.2)'

    do i = 1, options%tot_cells
        do layer = 1, soil_db(cell(i)%soil_id)%num_layers

            ! this makes write statements more readable
            h = soil(i)%lyr(layer)%h_
            pond = soil(i)%h_pond
            t = sum(soil(i)%lyr(layer)%h_t_day)
            e = sum(soil(i)%h_e_day)
            irr = sum(soil(i)%h_irr_day)
            inf = sum(soil(i)%h_inf_day)
            perc = sum(soil(i)%lyr(layer)%h_perc_day)
            rain = weather%h_rain(dos, i)

            if (layer == 1) then
                write (io_units%out_bal, form1) dos, date, i, layer, h, perc, t, e, inf, irr, pond, rain
            else
                write (io_units%out_bal, form2) dos, date, i, layer, h, perc, t
            end if
        end do
    end do
    write (io_units%out_lyr_mm, *) &
    & soil(1)%lyr(1)%h_, soil(1)%lyr(2)%h_, soil(2)%lyr(1)%h_, soil(2)%lyr(2)%h_, &
    & soil(3)%lyr(1)%h_, soil(3)%lyr(2)%h_, 0, 0
end subroutine write_daily_outputs

end module mod_sim_loop