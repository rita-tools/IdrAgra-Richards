module mod_sim_loop
use mod_initialization, only: options, weather_time_series, crop_time_series, soil_status, io_units, soil_db
use mod_spacetime, only: is_leap, get_date_string, update_date
use mod_solve_balance, only: solve_cell_balance
use mod_utility, only: kn
implicit none
private
public :: execute_sim_loop
contains

subroutine execute_sim_loop(weather, crop, soil)
    type(weather_time_series), intent(in) :: weather
    type(crop_time_series), intent(in) :: crop
    type(soil_status), intent(inout) :: soil(:)

    integer :: i, j, doy, year
    real(kn) :: h_forecast

    doy = options%start_doy
    year = options%start_year

    day_by_day: do i = 1, options%sim_length
        if (doy == 1) print *, "simulating year", year
!       if (doy == 1 .and. year /= options%start_year) then call set_new_year()                                  ! if initialization for first year is before loop
! or:   if (doy == 1 .or. (year == options%start_year .and. doy == options%start_doy)) then call set_new_year()  ! includes initialization for first year

        cell_by_cell : do j = 1, options%tot_cells
            h_forecast = sum(weather%h_rain(i:min(i + options%fc_days, size(weather%h_rain, 1)), j)) ! sums rain from day i to day i+fc_days. 
                                                                                                     ! Extra code avoids unexpected behaviour in final days of simulation
            call solve_cell_balance(                                                                                 &
            &    weather%h_rain(i,j), weather%hum_min(i,j), weather%wind(i,j), h_forecast,                           & ! <-- weather
            &    crop%et0(i,j), crop%root_z(i, j), crop%kcb(i, j), crop%lai(i, j), crop%height(i, j),                & ! <-- crop
            &    soil(j)%id, soil(j)%h_pond, soil(j)%fw, soil(j)%lyr, soil(j)%h_e_day, soil(j)%h_inf_day,            & ! <-- soil
            &    soil(j)%h_irr_day                                                                                   ) ! <-- other
        end do cell_by_cell

        call write_daily_outputs(i, year, doy, soil(:))
        call update_date(doy, year)
    end do day_by_day

end subroutine execute_sim_loop

subroutine write_daily_outputs(dos, year, doy, soil)
    integer, intent(in) :: year, doy, dos
    type(soil_status), intent(in) :: soil(:)
    real(kn) :: h, pond, perc, irr, inf, e, t
    integer :: cell, layer
    character(len=128) :: form1, form2
    character(len=10) :: date

    form1 = '(I10, 1X, A10, 1X, I10, 1X, I10, 1X, F10.2, 1X, F10.2, 1X, F10.2, 1X, F10.2, 1X, F10.2, 1X, F10.2, 1X, F10.2)'
    form2 = '(I10, 1X, A10, 1X, I10, 1X, I10, 1X, F10.2, 1X, F10.2, 1X, F10.2)'

    date = get_date_string(year, doy, options%eu_date)

    do cell = 1, options%tot_cells
        do layer = 1, soil_db(cell)%num_layers
            
            ! this makes write statements more readable (at the cost of execution time?)
            h = soil(cell)%lyr(layer)%h_
            pond = soil(cell)%h_pond
            t = sum(soil(cell)%lyr(layer)%h_t_day)
            e = sum(soil(cell)%h_e_day)
            irr = sum(soil(cell)%h_irr_day)
            inf = sum(soil(cell)%h_inf_day)
            perc = sum(soil(cell)%lyr(layer)%h_perc_day)

            if (layer == 1) then
                write (io_units%out_bal, form1) dos, date, cell, layer, h, perc, t, e, inf, irr, pond
            else
                write (io_units%out_bal, form2) dos, date, cell, layer, h, perc, t
            end if
        end do
    end do
end subroutine write_daily_outputs

end module mod_sim_loop