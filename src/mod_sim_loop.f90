module mod_sim_loop
use mod_soil, only: soil_status, cell_information
use mod_settings, only: opts, pars, arg
use mod_crop, only: crop_time_series, update_crop_status
use mod_weather, only: weather_time_series, calc_forecast_rain
use mod_spacetime, only: get_date_string, update_doy
use mod_solve_balance, only: solve_cell_balance
use mod_utility, only: rk, itop, itoa, pause_and_stop, no_value
use mod_output, only: write_control_cell_balance, write_control_cell_pheno, write_control_cell_moisture
use mod_databases, only: land_db, soil_db
use mod_decision_tables, only: fetch_dtbls_arguments, update_dtbls_argument
use mod_soil, only: soil_status, cell_information, switch_paddy_condition
use mod_irrigation, only: calc_daily_irrigation
use mod_et, only: distribute_et
use mod_logger, only: logi, logw, loge
implicit none
private
public :: execute_sim_loop
contains

subroutine execute_sim_loop(w_ts, c_ts, soil, cell)
    type(weather_time_series), intent(in) :: w_ts    ! weather time series, containing all weather data for the simulation period
    type(crop_time_series), intent(inout) :: c_ts    ! crop time series, containing all phenological data for the simulation period
    type(soil_status), intent(inout) :: soil(:)      ! current soil status
    type(cell_information), intent(inout) :: cell(:) ! cell information (basic info + ids to look up databases) (set as inout because of possible paddy switching)

    integer :: warmup_year = 0, d, c, doy, year
    real(rk) :: h_forecast, kc_max, p_raw, temp_avg
    real(rk), allocatable :: h_irr_day(:), dtbls_args(:)
    character(len=10) :: date
    logical, save :: warming_up
    logical :: sow, harvest

    if (opts%needs_warmup) then
        warming_up = .true.
        print *, "-----------------------------------------------------------------------"
        print *, "                       Running warmup period...                        "
        print *, "-----------------------------------------------------------------------"
    else
        warming_up = .false.
    end if

    allocate(h_irr_day(opts%tot_cells))

    doy = opts%start_date%doy
    year = opts%start_date%year

    day_by_day: do d = 1, opts%warmup_days + opts%sim_length

        if (warming_up .and. d > opts%warmup_days) then
            warming_up = .false.
            print *, ""
            print *, "-----------------------------------------------------------------------"
            print *, "            Warmup period ended. Starting simulation loop.             "
            print *, "             From now on, output files will be generated.              "
            print *, "-----------------------------------------------------------------------"
            doy = opts%start_date%doy
            year = opts%start_date%year
        end if

        if (doy == 1) then
            print *, "" ! blank line for clarity
            if (warming_up) then
                warmup_year = warmup_year + 1
                call logi("Simulating warmup year"//itop(year)//"["//itoa(warmup_year)//"/"//itoa(opts%warmup_years)//"]...")
            else
                call logi("Simulating year "//itoa(year)//"...")
            end if
        end if
        if (arg%verbose) call logi("Simulating day "//itoa(doy)//"...")

        date = get_date_string(year, doy)

        cell_by_cell: do c = 1, opts%tot_cells

            temp_avg = 0.5 * (w_ts%temp_max(d,c) + w_ts%temp_min(d,c))

            ! Calculates forecast rain
            call calc_forecast_rain(w_ts%h_rain(:,c), pars%fc_days, d, opts%sim_length, h_forecast)

            ! Stores decision table arguments for the current cell (c) on the current day (d) in dtbls_args
            call fetch_dtbls_arguments(doy, c_ts%gdd(d-1,c), soil(c)%h_pond, soil(c)%lyr(1)%h_, h_forecast, &
                                      & no_value, temp_avg, cell(c)%irr_method, dtbls_args                  )

            ! Updates crop phenology and variables for the current cell (c) on the current day (d), updating c_ts
            call update_crop_status(w_ts%temp_max(d,c), w_ts%temp_min(d,c), cell(c)%latitude, dtbls_args, date, &
                                   & c, d, cell(c)%soil_id(), cell(c)%landuse_id, doy, c_ts, sow, harvest       )

            ! If rice was sown or harvested, switches the active soil id between normal and paddy-fied
            if (sow.and.c_ts%id(d,c)==9 .or. harvest.and.c_ts%id(d-1,c)==9) then
                call switch_paddy_condition(date, c, sow, harvest, cell(c), soil(c))
            end if

            ! Uses the updated root length to get the exploration fraction and transpiration demand for each soil layer
            call distribute_et(c_ts%root_z(d,c), c_ts%id(d,c), cell(c)%soil_id(), date, c, soil(c)%lyr, soil(c)%t_average)
            call update_dtbls_argument(dtbls_args, opts%dtbls_col_idx%t_soil_weighted, soil(c)%t_average) ! t_average is only known after distribute_et is run

            ! Calculates daily irrigation demand for the current cell (c) on the current day (d). While at it, obtains some variables that are needed in solve_cell_balance() (p_raw, kc_max, fe)
            call calc_daily_irrigation(w_ts%wind(d,c), w_ts%hum_min(d,c), w_ts%et0(d,c),                        &!<-- weather
                                      & c_ts%is_growing(d,c), c_ts%id(d,c), c_ts%height(d,c), c_ts%kc_b(d,c),   &!<-- crop
                                      & cell(c)%soil_id(), soil(c)%lyr(:)%et_frac, soil(c)%lyr(:)%h_,           &!<-- soil
                                      & soil(c)%lyr(:)%k_expl, soil(c)%fw,                                      &!<-- soil
                                      & opts%sim_mode, cell(c)%irr_method, date, c, dtbls_args, soil(c)%h_pond, &!<-- misc.
                                      & h_irr_day(c), kc_max, p_raw, soil(c)%fe                                 )!<-- outputs

            ! Solves the balance for the current cell (c) on the current day (d)
            call solve_cell_balance(w_ts%h_rain(d,c), w_ts%et0(d,c),                                         &!<-- weather
                                   & c_ts%id(d,c), c_ts%kc_b(d,c), c_ts%lai(d,c), c_ts%cn_pheno(d,c),        &!<-- crop
                                   & cell(c)%soil_id(), soil(c)%h_pond, soil(c)%fw, soil(c)%fe, soil(c)%lyr, &!<-- soil
                                   & soil(c)%h_e_24, soil(c)%h_inf_24, soil(c)%h_runoff,                     &!<-- fluxes
                                   & h_irr_day(c), cell(c)%slope, cell(c)%irr_method, date, c, kc_max, p_raw )!<-- misc.

        end do cell_by_cell

        ! Saves outputs for the current day
        if (.not. warming_up .or. opts%print_warmup) call pass_outputs(w_ts, soil, d, date, h_irr_day, c_ts, cell(:)%soil_id())

        call update_doy(doy, year, warming_up)
    end do day_by_day

    print *, ''
    call logi("Simulation loop reached the end of the simulation period! Finalizing...")
end subroutine execute_sim_loop

! Acts as a link between the simulation loop and the output module.
subroutine pass_outputs(w_ts, soil, d, date, h_irr_day, c_ts, soil_id)
    type(weather_time_series), intent(in) :: w_ts
    type(crop_time_series), intent(in) :: c_ts
    type(soil_status), intent(in) :: soil(:)
    integer, intent(in) :: d, soil_id(:)
    character(len=10), intent(in) :: date
    real(rk), intent(in) :: h_irr_day(:)

    ! todo: implement time-steps. Possibly a system with "save" variables to store cumulative daily values to print monthly or yearly
    if (trim(opts%time_step) /= "daily") then
        print *, "Currently, v3 only supports daily time steps for output. Please change the time step in idragra_parameters.txt"
        call pause_and_stop
    end if

    call write_control_cell_balance(d, date, soil(:), w_ts, h_irr_day(:), soil_id(:))
    call write_control_cell_pheno(d, date, c_ts)
    call write_control_cell_moisture(d, date, soil(:), soil_id(:))
end subroutine pass_outputs

end module mod_sim_loop