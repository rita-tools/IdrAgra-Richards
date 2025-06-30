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

subroutine execute_sim_loop(w_ts, c_ts, soil, cell)
    type(weather_time_series), intent(in) :: w_ts ! weather time series, containing all weather data for the simulation period
    type(crop_time_series), intent(in) :: c_ts    ! crop time series, containing all phenological data for the simulation period
    type(soil_status), intent(inout) :: soil(:)   ! current soil status
    type(cell_info), intent(in) :: cell(:)        ! cell information (basic info + ids to look up databases)

    integer :: d, c, doy, year
    real(rk) :: h_forecast
    real(rk), allocatable :: h_irr_day(:)
    character(len=10) :: date

    allocate(h_irr_day(options%tot_cells))
    doy = options%start_date%doy
    year = options%start_date%year

    day_by_day: do d = 1, options%sim_length
        if (doy == 1) print *, "Simulating year", itoa(year), "..."

        date = get_date_string(year, doy, options%eu_date)

        cell_by_cell : do c = 1, options%tot_cells
            h_forecast = sum(w_ts%h_rain(d:min(d + params%fc_days, size(w_ts%h_rain, 1)), c)) ! sums rain from current day (d) to day d+fc_days. 
                                                                                              ! min(...,c) avoids unexpected behaviour in final days of simulation
            call solve_cell_balance(                                                                                 &
            &    w_ts%h_rain(d,c), w_ts%hum_min(d,c), w_ts%wind(d,c), h_forecast, w_ts%et0(d,c),                     &!<-- weather
            &    c_ts%id(d,c), c_ts%root_z(d,c), c_ts%kcb(d,c), c_ts%lai(d,c), c_ts%height(d,c), c_ts%cn_pheno(d,c), &!<-- crop
            &    cell(c)%soil_id, soil(c)%h_pond, soil(c)%fw, soil(c)%lyr, soil(c)%h_e_24, soil(c)%h_inf_24,         &!<-- soil
            &    h_irr_day(c), cell(c)%slope, cell(c)%irr_method, date, c                                            )!<-- other
        end do cell_by_cell
        call write_daily_outputs(d, date, soil(:), cell, w_ts, h_irr_day)
        call update_doy(doy, year)
    end do day_by_day

    print *, ''
    print *, "Simulation loop reached the end of the simulation period! Finalizing..."
end subroutine execute_sim_loop

end module mod_sim_loop