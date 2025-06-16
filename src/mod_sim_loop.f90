module mod_sim_loop
use mod_initialization, only: soil_status, io_units, cell_info
use mod_settings, only: options, params
use mod_cropcoeff, only: crop_time_series
use mod_weather, only: weather_time_series
use mod_spacetime, only: is_leap, get_date_string, update_doy
use mod_solve_balance, only: solve_cell_balance
use mod_utility, only: rk, itoa
use mod_output, only: write_daily_outputs
implicit none
private
public :: execute_sim_loop
contains

subroutine execute_sim_loop(weather, crop, soil, cell)
    type(weather_time_series), intent(in) :: weather ! possibly rename to weather_ts for clarity
    type(crop_time_series), intent(in) :: crop       ! possibly rename to crop_ts for clarity
    type(soil_status), intent(inout) :: soil(:)
    type(cell_info), intent(in) :: cell(:)

    integer :: d, c, doy, year
    real(rk) :: h_forecast
    real(rk), allocatable :: h_irr_day(:)
    character(len=10) :: date

    allocate(h_irr_day(options%tot_cells))
    doy = options%start_date%doy
    year = options%start_date%year

    day_by_day: do d = 1, options%sim_length
        if (doy == 1) print *, "Simulating year", itoa(year)

        date = get_date_string(year, doy, options%eu_date)

        cell_by_cell : do c = 1, options%tot_cells
            if (d == 145 .and. c==2) then
                print *, "hello! I'm debugging"
            end if
            h_forecast = sum(weather%h_rain(d:min(d + params%fc_days, size(weather%h_rain, 1)), c)) ! sums rain from day i to day i+fc_days. 
                                                                                                     ! min() avoids unexpected behaviour in final days of simulation
            call solve_cell_balance(                                                                                 &
            &    weather%h_rain(d,c), weather%hum_min(d,c), weather%wind(d,c), h_forecast, weather%et0(d,c),         &!<-- weather
            &    crop%id(d,c), crop%root_z(d,c), crop%kcb(d,c), crop%lai(d,c), crop%height(d,c), crop%cn_pheno(d,c), &!<-- crop
            &    cell(c)%soil_id, soil(c)%h_pond, soil(c)%fw, soil(c)%lyr, soil(c)%h_e_24, soil(c)%h_inf_24,         &!<-- soil
            &    h_irr_day(c), cell(c)%slope, cell(c)%irr_method, date, c                                            )!<-- other
        end do cell_by_cell
        call write_daily_outputs(d, date, soil(:), cell, weather, h_irr_day)
        call update_doy(doy, year)
    end do day_by_day

    print *, "Simulation loop reached the end of the simulation period! Finalizing..."
end subroutine execute_sim_loop

end module mod_sim_loop