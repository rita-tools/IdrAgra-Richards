program standalone_main
use mod_spacetime, only: get_sim_length, is_leap, get_date_string, update_doy, get_daylight_hrs
use mod_utility, only: rk, itoa, itop, no_value, pad_2d, pause_and_stop, import_time_series, &
                     & open_input_file, split_into_tokens, array_to_string, get_sim_duration
use mod_technical, only: get_os_information, get_cwd, set_halting_policy, wait_for_input
use mod_runoff, only: load_cn_table
use mod_databases, only: import_databases, soil_db, land_db, irr_db
use mod_crop, only: crop_time_series, initialize_crop_ts, set_starting_crops, update_crop_status
use mod_weather, only: weather_time_series, read_weather_ts, calc_et0, calc_forecast_rain
use mod_settings, only: opts, pars, paths, read_user_options, arg, look_for_command_arguments, print_arguments_help
use mod_decision_tables, only: import_decision_tables, fetch_dtbls_arguments, update_dtbls_argument, dtbl_col_n, &
                             & dtbl_crop_id, dtbl_t_soil_weighted
use mod_soil, only: soil_status, initialize_layer_state_from_theta
use mod_timing, only: reset_runtime_timers, consult_decision_table_time_s, iterate_profile_balance_time_s, &
                    & timer_start, timer_stop_add, percent_string
use mod_cell, only: cell_information
use mod_logger, only: loge, logw, logi
use mod_output, only: prepare_output_files, write_balance, write_control_cell_pheno, write_control_cell_moisture, &
                    & print_final_condition, close_output_files
use mod_irrigation, only: calc_daily_irrigation
use mod_et, only: distribute_et
use mod_solve_balance, only: solve_cell_balance, reset_timestep_usage_counters, print_timestep_usage_summary, &
                           & print_nonconvergence_diagnostics
implicit none

#ifndef IDRAGRA_VERSION
#define IDRAGRA_VERSION "unknown"
#endif

#ifndef IDRAGRA_BUILD_DATE
#define IDRAGRA_BUILD_DATE "unknown"
#endif

character(len=*), parameter :: VERSION = IDRAGRA_VERSION
character(len=*), parameter :: BUILD_DATE = IDRAGRA_BUILD_DATE

type(weather_time_series) :: w_ts
type(crop_time_series) :: c_ts
type(soil_status), allocatable :: soil(:)
type(cell_information), allocatable :: cell(:)
real(rk), allocatable :: wtab_ts(:,:)

logical :: warming_up = .false.
integer :: current_day = 1
integer :: warmup_year = 0
real(rk), parameter :: default_wtable_z = 9999._rk
real(rk), allocatable :: h_irr_day(:)
real(rk), allocatable :: temp_max(:), temp_min(:), wind(:), hum_min(:), et0(:), h_rain(:)
real(rk), allocatable :: gdd_prev(:)
integer, allocatable :: crop_id_prev_day(:)

integer(kind=8) :: clock_start
character(len=8) :: exec_time_string
real(rk) :: exec_time_ms_std
real(rk) :: exec_time_s
real(rk) :: initialization_time_s = 0._rk
real(rk) :: update_crop_status_time_s = 0._rk
real(rk) :: pass_outputs_time_s = 0._rk
character(len=1024) :: sim_path

call system_clock(clock_start)
call reset_runtime_timers()
call set_halting_policy()

print *, ''
print *, "======================================================================="
print *, "                      IdrAgra v3 alpha - Welcome!                      "
print *, "======================================================================="
print *, ''
print *, "You are running version ", VERSION, ", compiled on ", BUILD_DATE
print *, ''

if (VERSION == "unknown") then
    print *, "Release version is unknown. If you compiled the code yourself, doublecheck the Makefile."
    print *, ''
end if

call look_for_command_arguments()
if (arg%help) call print_arguments_help

sim_path = trim(get_cwd())
if (index(sim_path, 'ERROR:') == 1) sim_path = '.'

call initialize_standalone()

if (arg%preview) then
    call print_parameters()
    call print_initial_condition()
end if

print *, ''
print *, "======================================================================="
print *, "                      Beginning simulation loop...                     "
print *, "      (input files are no longer needed and may be edited freely)      "
print *, "======================================================================="
print *, ''

initialization_time_s = time_since_start(clock_start)
call execute_standalone_loop()
call finalize_standalone()
call wait_for_input()

contains

subroutine initialize_standalone()
    character(len=64) :: options_file

    print *, ''
    print *, "======================================================================="
    print *, "                      Initializing simulation...                       "
    print *, "======================================================================="
    print *, ''

    call get_os_information()

    if (arg%custom_filename) then
        options_file = arg%options_file
    else
        options_file = 'idragra_parameters.txt'
    end if

    call logi('Reading '//trim(options_file)//'...')
    call read_user_options(sim_path, options_file)
    opts%sim_length = get_sim_length(opts%start_date, opts%end_date)
    opts%warmup_days = merge(opts%warmup_years*366, opts%warmup_years*365, is_leap(opts%start_date%year))
    if (opts%needs_modflow_sim) then
        call loge('Standalone mode cannot run with needs_modflow_sim = T. Use the DLL/Python workflow or disable MODFLOW coupling.')
        call pause_and_stop
    end if
    call logi(trim(options_file)//' successfully imported!')
    call logi('Simulation length:'//itop(opts%sim_length)//'days.')
    call logi('Warmup period:'//itop(opts%warmup_days)//'days.')
    call logi('control cells: '//array_to_string(opts%control_cells, ",")//' (certain outputs are only printed for these cells)')

    print *, ''
    call logi('Reading databases...')
    call import_databases()
    call logi('Finished reading databases!')

    print *, ''
    call logi('Importing cell information...')
    call import_cell_info()
    opts%tot_cells = size(cell)
    call logi('Found information about'//itop(opts%tot_cells)//'simulation cells.')

    print *, ''
    call logi('Importing weather time series...')
    call read_weather_ts(w_ts)
    call calc_et0(cell(:)%latitude, cell(:)%altitude, w_ts)
    call logi('Weather time series successfully imported!')

    print *, ''
    call logi('Allocating crop time series...')
    call initialize_crop_ts(c_ts)
    call logi('Crop time series successfully allocated!')

    call load_cn_table()

    if (opts%wtable_is_measured) then
        print *, ''
        call logi('Importing water table time series...')
        allocate(wtab_ts(opts%tot_cells, opts%sim_length))
        wtab_ts(:,:) = import_time_series(opts%sim_length, opts%tot_cells, paths%wtab_fold, paths%wtable, arg%reckless)
        call logi('Water table time series successfully imported!')
    end if

    print *, ''
    call logi('Setting initial moisture condition...')
    call set_initial_moisture_condition()
    call logi('Initial moisture condition successfully set!')

    print *, ''
    call logi('Importing decision tables...')
    call import_decision_tables(paths%dtbls)
    call logi('Decision tables successfully imported!')

    if (opts%needs_warmup) call pad_data_for_warmup()

    call set_starting_crops(cell, w_ts%temp_max, w_ts%temp_min, c_ts)
    call prepare_output_files(cell)

    print *, ''
    call logi("Simulation initialization complete!")
end subroutine initialize_standalone

subroutine import_cell_info()
    integer :: cell_id, soil_id, district_id, landuse_id, irr_method
    integer :: unit, iostat, i, max_cell_id, n_cells
    real(rk) :: slope, latitude, altitude
    character(len=256) :: line

    open(newunit=unit, file=paths%cell_info, status="old", action="read", iostat=iostat)
    if (iostat /= 0) then
        call loge("Couldn't open file: "//paths%cell_info//" in root folder.")
        call pause_and_stop
    end if
    max_cell_id = 0
    n_cells = 0

    read(unit, '(A)', iostat=iostat) line
    do
        read(unit, *, iostat=iostat) cell_id, soil_id, district_id, irr_method, slope, latitude, altitude
        if (iostat /= 0) exit
        if (cell_id > max_cell_id) max_cell_id = cell_id
        n_cells = n_cells + 1
    end do
    allocate(cell(max_cell_id))

    do i = 1, max_cell_id
        cell(i)%soil_id = 0
        cell(i)%landuse_id = 0
        cell(i)%district_id = 0
        cell(i)%irr_method = 0
        cell(i)%slope = 0.0
        cell(i)%latitude = 0.0
        cell(i)%altitude = 0.0
        cell(i)%wtable_z = default_wtable_z
    end do

    rewind(unit)
    read(unit, '(A)', iostat=iostat) line
    do
        read(unit, *, iostat=iostat) cell_id, soil_id, landuse_id, district_id, irr_method, slope, latitude, altitude
        if (iostat /= 0) exit
        cell(cell_id)%soil_id = soil_id
        cell(cell_id)%district_id = district_id
        cell(cell_id)%landuse_id = landuse_id
        cell(cell_id)%slope = slope
        cell(cell_id)%latitude = latitude
        cell(cell_id)%altitude = altitude
        cell(cell_id)%irr_method = merge(irr_method, 0, opts%sim_mode /= 0)
        cell(cell_id)%area_m2 = pars%cell_size_m2
        cell(cell_id)%wtable_z = default_wtable_z

        if (arg%verbose) then
            if (all(soil_db(:)%id /= soil_id)) then
                call loge('Invalid reference to soil with ID '//itop(soil_id)//&
                        &', which is not present in the soil database.', cell=cell_id)
                call pause_and_stop
            end if
            if (all(land_db(:)%id /= landuse_id)) then
                call loge('Invalid reference to landuse with ID '//itop(landuse_id)//&
                        &', which is not present in the landuse database.', cell=cell_id)
                call pause_and_stop
            end if
            if (opts%sim_mode /= 0) then
                if (all(irr_db(:)%id /= irr_method)) then
                    call loge('Invalid reference to irrigation method with ID '//itop(irr_method)//&
                            &', which is not present in the irrigation database.', cell=cell_id)
                    call pause_and_stop
                end if
            end if
        end if
    end do
    close(unit)

    if (any(opts%control_cells > size(cell))) then
        call loge('Control cells IDs cannot be greater than the total number of cells ('//itoa(size(cell))//').')
        call pause_and_stop
    end if
end subroutine import_cell_info

subroutine set_initial_moisture_condition()
    real(rk), dimension(9) :: theta, h_store, psi
    character(len=512) :: path
    character(len=170) :: line
    character(len=16), dimension(10) :: tokens
    integer :: c, i, s_id, ios, cell_n, n_layers, unit, n_tokens, n_theta
    logical :: first_iteration

    first_iteration = .true.
    allocate(soil(opts%tot_cells))
    c = 0
    do while (c < opts%tot_cells)
        c = c + 1

        if (opts%needs_warmup .or. trim(paths%init_condition) == '') then
            if (first_iteration) then
                call logi('Setting all layers to field capacity...')
                first_iteration = .false.
            end if

            s_id = cell(c)%soil_id
            n_layers = soil_db(s_id)%num_layers
            do i = 1, n_layers
                theta(i) = soil_db(s_id)%t_fc(i)
            end do
            cell_n = c
        else
            if (first_iteration) then
                path = trim(paths%soil_fold)//trim(paths%init_condition)
                call logi('Importing custom initial condition from file: '//trim(path))
                first_iteration = .false.
                call open_input_file(path, arg%reckless, unit)
            end if

            read(unit, '(A)', iostat=ios) line
            if (ios /= 0) then
                call loge('Reached end of file '//trim(path)//' before reading all cells. &
                         &Verify that the file has the correct number of entries ('//itoa(opts%tot_cells)//').')
                call pause_and_stop
            end if

            call split_into_tokens(line, tokens, n_tokens)
            read(tokens(1), *, iostat=ios) cell_n
            if (ios /= 0) then
                call loge('Could not read the cell id in InitConditionFile line: '//trim(line))
                call pause_and_stop
            end if
            if (cell_n > opts%tot_cells) then
                call logw("initial condition file references cell "//itop(cell_n)//", which is higher than &
                         &the total cell number ("//itop(opts%tot_cells)//").")
                c = c - 1
                cycle
            end if

            s_id = cell(cell_n)%soil_id
            n_layers = soil_db(s_id)%num_layers
            theta(1:n_layers) = soil_db(s_id)%t_fc(1:n_layers)
            n_theta = min(n_tokens - 1, n_layers)
            if (n_theta > 0) read(tokens(2:n_theta+1), *) theta(1:n_theta)
            if (n_layers /= n_tokens-1) then
                call logw('In cell'//itop(cell_n)//"the number of entries in InitConditionFile ("//itop(n_tokens-1)//&
                         &") doesn't match the layers number in the soil database ("//itop(n_layers)//').')
                if (n_tokens - 1 < n_layers) then
                    call logw('Missing initial moisture values in cell'//itop(cell_n)//'were set to field capacity.')
                end if
            end if
        end if

        allocate(soil(cell_n)%lyr(n_layers))
        call initialize_layer_state_from_theta(s_id, theta(1:n_layers), soil_db(s_id)%thickness(1:n_layers), &
                                             & h_store(1:n_layers), psi(1:n_layers))
        do i = 1, n_layers
            soil(cell_n)%lyr(i)%h = h_store(i)
            soil(cell_n)%lyr(i)%psi = psi(i)
        end do
    end do
end subroutine set_initial_moisture_condition

subroutine pad_data_for_warmup()
    integer :: pad

    pad = opts%warmup_days
    call logi('Padding data for warmup period of'//itop(pad)//'days...')

    call pad_2d(w_ts%temp_max, pad)
    call pad_2d(w_ts%temp_min, pad)
    call pad_2d(w_ts%hum_min,  pad)
    call pad_2d(w_ts%hum_max,  pad)
    call pad_2d(w_ts%wind,     pad)
    call pad_2d(w_ts%h_rain,   pad)
    call pad_2d(w_ts%rad,      pad)
    call pad_2d(w_ts%et0,      pad)

    call pad_2d(c_ts%id,         pad)
    call pad_2d(c_ts%root_z,     pad)
    call pad_2d(c_ts%lai,        pad)
    call pad_2d(c_ts%kc_b,       pad)
    call pad_2d(c_ts%height,     pad)
    call pad_2d(c_ts%cn_pheno,   pad)
    call pad_2d(c_ts%gdd,        pad)
    call pad_2d(c_ts%is_growing, pad)
    call pad_2d(c_ts%vern_days,  pad)

    if (opts%wtable_is_measured) then
        call pad_2d(wtab_ts, pad)
    end if

    call logi('Padding complete!')
end subroutine pad_data_for_warmup

subroutine start_loop(doy, year)
    integer, intent(out) :: doy, year

    if (opts%needs_warmup) then
        warming_up = .true.
        print *, "-----------------------------------------------------------------------"
        print *, "                       Running warmup period...                        "
        print *, "-----------------------------------------------------------------------"
    else
        warming_up = .false.
    end if
    current_day = 1
    warmup_year = 0
    call reset_timestep_usage_counters()

    if (allocated(h_irr_day)) deallocate(h_irr_day)
    if (allocated(temp_max)) deallocate(temp_max)
    if (allocated(temp_min)) deallocate(temp_min)
    if (allocated(wind)) deallocate(wind)
    if (allocated(hum_min)) deallocate(hum_min)
    if (allocated(et0)) deallocate(et0)
    if (allocated(h_rain)) deallocate(h_rain)
    if (allocated(gdd_prev)) deallocate(gdd_prev)
    if (allocated(crop_id_prev_day)) deallocate(crop_id_prev_day)

    allocate(h_irr_day(opts%tot_cells))
    allocate(temp_max(opts%tot_cells), temp_min(opts%tot_cells))
    allocate(wind(opts%tot_cells), hum_min(opts%tot_cells))
    allocate(et0(opts%tot_cells), h_rain(opts%tot_cells))
    allocate(gdd_prev(opts%tot_cells), crop_id_prev_day(opts%tot_cells))

    doy = opts%start_date%doy
    year = opts%start_date%year
end subroutine start_loop

subroutine execute_standalone_loop()
    integer :: day, doy, year, total_days

    call start_loop(doy, year)
    total_days = opts%sim_length + opts%warmup_days

    do day = 1, total_days
        call run_one_day(doy, year)
    end do

    call logi('Reached the end of the simulation period')
end subroutine execute_standalone_loop

subroutine run_one_day(doy, year)
    integer, intent(inout) :: doy, year
    integer :: c, d
    character(len=10) :: date

    if (current_day > size(w_ts%temp_max, dim=2)) then
        call loge('Attempted to run beyond the available simulation data at day index '//itoa(current_day)//'.')
        call pause_and_stop
    end if
    d = current_day

    if (opts%wtable_is_measured) then
        cell(:)%wtable_z = wtab_ts(:, d)
    else
        cell(:)%wtable_z = default_wtable_z
    end if

    if (warming_up .and. d > opts%warmup_days) then
        warming_up = .false.
        print *, ""
        print *, "-----------------------------------------------------------------------"
        print *, "            Warmup period ended. Starting simulation loop.             "
        print *, "             From now on, output files will be generated.              "
        print *, "-----------------------------------------------------------------------"
        doy = opts%start_date%doy
        year = opts%start_date%year
        call reset_timestep_usage_counters()
    end if

    if (doy == 1) then
        print *, ""
        if (warming_up) then
            warmup_year = warmup_year + 1
            call logi("Simulating warmup year"//itop(year)//"["//itoa(warmup_year)//"/"//itoa(opts%warmup_years)//"]...")
        else
            call logi("Simulating year "//itoa(year)//"...")
        end if
    end if
    if (arg%verbose) call logi("Simulating day "//itoa(doy)//"...")

    date = get_date_string(year, doy)

    temp_max(:) = w_ts%temp_max(:, d)
    temp_min(:) = w_ts%temp_min(:, d)
    wind(:) = w_ts%wind(:, d)
    hum_min(:) = w_ts%hum_min(:, d)
    et0(:) = w_ts%et0(:, d)
    h_rain(:) = w_ts%h_rain(:, d)
    gdd_prev(:) = c_ts%gdd(:, d-1)
    crop_id_prev_day(:) = c_ts%id(:, d-1)

    do c = 1, opts%tot_cells
        call run_one_cell(c, d, doy, date)
    end do

    if (.not. warming_up .or. opts%print_warmup) call pass_outputs(d, date)

    current_day = current_day + 1
    call update_doy(doy, year, warming_up)
end subroutine run_one_day

subroutine run_one_cell(c, d, doy, date)
    integer, intent(in) :: c, d, doy
    character(len=10), intent(in) :: date

    integer(kind=8) :: timer_clock_start
    real(rk) :: dtbl_args(dtbl_col_n)
    real(rk) :: h_forecast, kc_max, p_raw, temp_avg, dlh

    temp_avg = 0.5_rk * (temp_max(c) + temp_min(c))
    dlh = get_daylight_hrs(doy, cell(c)%latitude)

    call calc_forecast_rain(w_ts%h_rain(c,:), pars%fc_days, d, size(w_ts%h_rain, dim=2), h_forecast)

    call fetch_dtbls_arguments(doy, gdd_prev(c), soil(c)%h_pond, soil(c)%lyr(1)%h, h_forecast, &
                              & no_value, temp_avg, cell(c)%irr_method, crop_id_prev_day(c), dtbl_args)

    call timer_start(timer_clock_start)
    call update_crop_status(temp_max(c), temp_min(c), dlh, dtbl_args, date, c,                  &
                           & d, cell(c)%soil_id, cell(c)%landuse_id, doy, c_ts, cell(c)%wtable_z)
    call timer_stop_add(timer_clock_start, update_crop_status_time_s)
    call update_dtbls_argument(dtbl_args, dtbl_crop_id, c_ts%id(c,d))

    call distribute_et(c_ts%root_z(c,d), c_ts%id(c,d), cell(c)%soil_id, date, c, soil(c)%lyr, soil(c)%t_rootzone)
    call update_dtbls_argument(dtbl_args, dtbl_t_soil_weighted, soil(c)%t_rootzone)

    call calc_daily_irrigation(wind(c), hum_min(c), et0(c),                                            &
                              & c_ts%id(c,d), c_ts%height(c,d), c_ts%kc_b(c,d),                        &
                              & cell(c)%soil_id, soil(c)%lyr(:)%et_frac, soil(c)%lyr(:)%h,             &
                              & soil(c)%lyr(:)%k_expl, soil(c)%fw,                                     &
                              & opts%sim_mode, cell(c)%irr_method, date, c, dtbl_args, soil(c)%h_pond, &
                              & h_irr_day(c), kc_max, p_raw, soil(c)%fe                                )

    call solve_cell_balance(h_rain(c), et0(c), dlh,                                                              &
                           & c_ts%id(c,d), c_ts%kc_b(c,d), c_ts%lai(c,d), c_ts%cn_pheno(c,d),                    &
                           & cell(c)%soil_id, soil(c)%h_pond, soil(c)%fw, soil(c)%fe, soil(c)%h_de, soil(c)%lyr, &
                           & soil(c)%h_e_24, soil(c)%h_inf_24, soil(c)%h_runoff, soil(c)%h_intercept,            &
                           & cell(c)%slope, cell(c)%irr_method, cell(c)%wtable_z,                                &
                           & h_irr_day(c), date, c, kc_max, p_raw, dtbl_args                                     )
end subroutine run_one_cell

subroutine pass_outputs(d, date)
    integer, intent(in) :: d
    character(len=10), intent(in) :: date
    integer(kind=8) :: timer_clock_start

    call timer_start(timer_clock_start)
    if (trim(opts%time_step) /= "daily") then
        print *, "Currently, v3 only supports daily time steps for output. Please change the time step in idragra_parameters.txt"
        call pause_and_stop
    end if

    call write_balance(d, date, soil(:), w_ts, h_irr_day, cell(:)%soil_id)
    call write_control_cell_pheno(d, date, c_ts, et0)
    call write_control_cell_moisture(d, date, soil(:))
    call timer_stop_add(timer_clock_start, pass_outputs_time_s)
end subroutine pass_outputs

subroutine finalize_standalone()

    print *, ''
    print *, "======================================================================="
    print *, "                       Finalizing simulation...                        "
    print *, "======================================================================="
    print *, ''

    call print_timestep_usage_summary()
    call print_nonconvergence_diagnostics()
    call close_output_files()
    if (.not. arg%succint) call print_final_condition(soil)

    call get_sim_duration(opts%tot_cells, opts%sim_length + opts%warmup_days, clock_start, exec_time_string, exec_time_ms_std)
    exec_time_s = time_since_start(clock_start)
    print *, ''
    call logi("Simulation complete!")
    call logi("It took "//exec_time_string//" (hh:mm:ss; includes pauses).")
    call logi("i.e. "//itop(int(exec_time_ms_std))//"ms per cell per year.")
    call logi("initialization: "//trim(percent_string(initialization_time_s, exec_time_s))//" of total runtime.")
    call logi("consult_decision_table: "//trim(percent_string(consult_decision_table_time_s, exec_time_s))//" of total runtime.")
    call logi("iterate_profile_balance: "//trim(percent_string(iterate_profile_balance_time_s, exec_time_s))//" of total runtime.")
    call logi("update_crop_status: "//trim(percent_string(update_crop_status_time_s, exec_time_s))//" of total runtime.")
    call logi("pass_outputs: "//trim(percent_string(pass_outputs_time_s, exec_time_s))//" of total runtime.")
end subroutine finalize_standalone

function time_since_start(clock_initial) result(elapsed_s)
    integer(kind=8), intent(in) :: clock_initial
    real(rk) :: elapsed_s
    integer(kind=8) :: clock_now, clock_rate

    call system_clock(clock_now, count_rate=clock_rate)
    if (clock_rate > 0_8) then
        elapsed_s = real(clock_now - clock_initial, rk) / real(clock_rate, rk)
    else
        elapsed_s = 0._rk
    end if
end function time_since_start

subroutine print_parameters()
    print *, "Here's the list of all the parameters that will be used in the simulation:"
    print *, "..."
    print *, "Actually, this feature is yet to be implemented!"
end subroutine print_parameters

subroutine print_initial_condition()
    print *, "Here's the initial condition of control cells:"
    print *, "..."
    print *, "Actually, this feature is yet to be implemented!"
end subroutine print_initial_condition

end program standalone_main
