module mod_sim_loop ! todo rename (mod_simulation?)
use mod_initialization, only: options, weather_time_series, crop_time_series, soil_status, io_units, soil_db, cell_info
use mod_spacetime, only: is_leap, get_date_string, update_doy
use mod_solve_balance, only: solve_cell_balance
use mod_utility, only: rk, itoa
use mod_output, only: write_daily_outputs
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
    real(rk), allocatable :: h_irr_day(:)
    character(len=10) :: date

    allocate(h_irr_day(options%tot_cells))
    doy = options%start_date%doy
    year = options%start_date%year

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
            &    cell(j)%soil_id, soil(j)%h_pond, soil(j)%fw, soil(j)%lyr, soil(j)%h_e_24, soil(j)%h_inf_24,         &!<-- soil
            &    h_irr_day(j), cell(j)%slope, cell(j)%irr_method, crop%cn_input_pheno(i,j), date, j                     )!<-- other
        end do cell_by_cell
        call write_daily_outputs(i, date, soil(:), cell, weather, h_irr_day)
        call update_doy(doy, year)
    end do day_by_day

end subroutine execute_sim_loop

end module mod_sim_loop