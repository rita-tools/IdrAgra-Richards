module mod_sim_loop
use mod_initialization, only: soil_status, cell_information
use mod_settings, only: options, params, arg
use mod_crop, only: crop_time_series, update_daily_pheno
use mod_weather, only: weather_time_series
use mod_spacetime, only: is_leap, get_date_string, update_doy
use mod_solve_balance, only: solve_cell_balance
use mod_utility, only: rk, itoa, pause_and_stop
use mod_output, only: write_outputs, write_control_cell_balance
use mod_databases, only: land_db
use mod_decision_tables, only: fetch_dtbls_arguments
implicit none
private
public :: execute_sim_loop
contains

subroutine execute_sim_loop(w_ts, c_ts, soil, cell)
    type(weather_time_series), intent(in) :: w_ts ! weather time series, containing all weather data for the simulation period
    type(crop_time_series), intent(inout) :: c_ts ! crop time series, containing all phenological data for the simulation period
    type(soil_status), intent(inout) :: soil(:)   ! current soil status
    type(cell_information), intent(in) :: cell(:) ! cell information (basic info + ids to look up databases)

    integer :: d, c, doy, year, days_left, forecast
    real(rk) :: h_forecast
    real(rk), allocatable :: h_irr_day(:), dtbls_args(:)
    character(len=10) :: date
    logical, save :: warming_up

    if (options%needs_warmup) then
        warming_up = .true.
        print *, "-----------------------------------------------------------------------"
        print *, "                       Running warmup period...                        "
        print *, "-----------------------------------------------------------------------"
    else
        warming_up = .false.
    end if

    allocate(h_irr_day(options%tot_cells))
    doy = options%start_date%doy
    year = options%start_date%year

    day_by_day: do d = 1, options%warmup_days + options%sim_length

        if (d > options%warmup_days .and. warming_up) then
            warming_up = .false.
            print *, "-----------------------------------------------------------------------"
            print *, "            Warmup period ended. Starting simulation loop.             "
            print *, "             From now on, output files will be generated.              "
            print *, "-----------------------------------------------------------------------"
            doy = options%start_date%doy
            year = options%start_date%year
        end if

        if (doy == 1) print *, "Simulating year", itoa(year), "..."
        if (arg%verbose) print *, "Simulating day", itoa(d), "..."

        date = get_date_string(year, doy, options%eu_date)

        cell_by_cell : do c = 1, options%tot_cells
            ! crop_id = c_ts%id(d,c)
            ! root_z = c_ts%root_z(d,c)
            ! kcb = c_ts%kcb(d,c)
            ! ... consider doing this to reduce clutter (however, consider they also need to pass the new value back!)

            ! Calculates forecast rain
            days_left = options%sim_length - d
            forecast = min(params%fc_days, days_left) ! avoids unexpected behaviour in final days of simulation
            h_forecast = sum(w_ts%h_rain(d:d+forecast, c))

            call fetch_dtbls_arguments(doy, c_ts%gdd(d-1,c), soil(c)%h_pond, soil(c)%lyr(1)%h_, h_forecast, options%sim_mode, &!<-- input
                                      & dtbls_args                                                                            )!<-- output

            ! Updates crop phenology and variables for the current cell (c) on the current day (d) [only if the landuse allows crop growth]
            call update_daily_pheno(                                                                            &
            &    w_ts%temp_max(d,c), w_ts%temp_min(d,c),                                            &!<-- weather
            &    c_ts,                                                                                          &!<-- crop
            &    cell(c)%soil_id,                                            &!<-- soil
            &    cell(c)%landuse_id, doy, cell(c)%latitude, date, c, d, dtbls_args                                          )!<-- other

            ! Solves the balance for the current cell (c) on the current day (d)
            call solve_cell_balance(                                                                                 &
            &    w_ts%h_rain(d,c), w_ts%hum_min(d,c), w_ts%wind(d,c), h_forecast, w_ts%et0(d,c),                     &!<-- weather
            &    c_ts%id(d,c), c_ts%root_z(d,c), c_ts%kcb(d,c), c_ts%lai(d,c), c_ts%height(d,c), c_ts%cn_pheno(d,c), &!<-- crop
            &    cell(c)%soil_id, soil(c)%h_pond, soil(c)%fw, soil(c)%lyr, soil(c)%h_e_24, soil(c)%h_inf_24,         &!<-- soil
            &    h_irr_day(c), cell(c)%slope, cell(c)%irr_method, date, c                                            )!<-- other

        end do cell_by_cell

        ! Saves outputs for the current day (if not in warmup period)
        if (.not. warming_up) call pass_outputs(w_ts, soil, d, date, h_irr_day, cell)

        call update_doy(doy, year, warming_up)
    end do day_by_day

    print *, ''
    print *, "Simulation loop reached the end of the simulation period! Finalizing..."
end subroutine execute_sim_loop

! Acts as a link between the simulation loop and the output module.
subroutine pass_outputs(w_ts, soil, d, date, h_irr_day, cell)
    type(cell_information), intent(in) :: cell(:)
    type(weather_time_series), intent(in) :: w_ts
    type(soil_status), intent(in) :: soil(:)
    integer, intent(in) :: d
    character(len=10), intent(in) :: date
    real(rk), intent(in) :: h_irr_day(:)

    ! todo: implement time-steps. Possibly a system with "save" variables to store cumulative daily values to print monthly or yearly
    if (trim(options%time_step) /= "daily") then
        print *, "Currently, v3 only supports daily time steps for output. Please change the time step in idragra_parameters.txt"
        call pause_and_stop
    end if

    call write_control_cell_balance(d, date, soil(:), w_ts, h_irr_day)

    ! old outputs used in early v3 testing, eventually to be updated/removed
    call write_outputs(d, date, soil(:), cell, w_ts, h_irr_day)

end subroutine pass_outputs

end module mod_sim_loop