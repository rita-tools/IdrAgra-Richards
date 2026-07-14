program standalone_main
use mod_spacetime, only: get_sim_length, is_leap, get_date_string, build_date_strings, update_doy
use mod_utility, only: rk, itoa, itop, pause_and_stop, import_time_series, array_to_string, get_sim_duration, percent_string
use mod_technical, only: get_os_information, get_cwd, set_halting_policy, wait_for_input
use mod_runoff, only: load_cn_table
use mod_databases, only: import_databases
use mod_crop, only: crop_time_series, initialize_crop_ts, set_starting_crops
use mod_weather, only: weather_time_series, read_weather_ts, calc_et0
use mod_settings, only: opts, paths, read_user_options, arg, look_for_command_arguments, print_arguments_help
use mod_irrigation, only: is_in_irrigation_season
use mod_decision_tables, only: import_decision_tables
use mod_soil, only: soil_status
use mod_cell, only: cell_information
use mod_logger, only: loge, logi
use mod_output, only: prepare_output_files, print_final_condition, close_output_files
use mod_solve_balance, only: reset_timestep_usage_counters, print_timestep_usage_summary, print_nonconvergence_diagnostics
use mod_loop, only: run_day_sequential, run_day_parallel, run_day_parallel_subset, pass_outputs
use mod_initialization, only: import_cell_info, switch_yearly_cell_info, set_initial_moisture_condition, &
                            & pad_data_for_warmup, configure_control_cell_simulation
use mod_pond, only: initialize_pond_thresholds
use mod_water_network, only: node_info, link_info, irrigation_unit_info, import_water_network, import_iu_turns,                &
                           & parallelization_rules, build_irrigation_units, find_parallelization_order, compute_network_flows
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
type(node_info), allocatable :: water_nodes(:)
type(link_info), allocatable :: network_links(:)
type(irrigation_unit_info), allocatable :: irrigation_units(:)
type(parallelization_rules) :: parallelization
real(rk), allocatable :: wtab_ts(:,:)

logical :: warming_up = .false.
integer :: current_day = 1
integer :: warmup_year = 0
real(rk), parameter :: default_wtable_z = 9999._rk
real(rk), allocatable :: h_irr_day(:)
real(rk), allocatable :: q_link_flow(:) ! irrigation flow through each network link for the day (m3/s)
real(rk), allocatable :: iu_supply_m3(:) ! remaining irrigation supply for each IU for the day (m3)

integer(kind=8) :: clock_start
character(len=8) :: exec_time_string
real(rk) :: exec_time_ms_std
real(rk) :: exec_time_s
real(rk) :: initialization_time_s = 0._rk
real(rk) :: cell_by_cell_time_s = 0._rk
real(rk) :: pass_outputs_time_s = 0._rk
character(len=1024) :: sim_path

call system_clock(clock_start)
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

if (.not. arg%reckless) then
    call logi('Before continuing, you might want to check any warnings emerged during initialization!')
    call logi('Note: pauses during program execution can be avoided by using the "-reckless" flag.')
    call wait_for_input()
end if

initialization_time_s = time_since_start(clock_start)
call execute_standalone_loop()
call finalize_standalone()

contains

subroutine initialize_standalone()
    character(len=64) :: options_file
    character(len=10), allocatable :: expected_dates(:)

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
        call loge('Standalone mode cannot run with needs_modflow_sim = T. Use the DLL/Python workflow or disable MODFLOW '&
                &'coupling.')
        call pause_and_stop
    end if
    call logi(trim(options_file)//' successfully imported!')
    call logi('Simulation length:'//itop(opts%sim_length)//'days.')
    call logi('Warmup period:'//itop(opts%warmup_days)//'days.')
    call logi('control cells: '//array_to_string(opts%control_cells, ",")//&
            &' (certain outputs are only printed for these cells)')

    print *, ''
    call logi('Reading databases...')
    call import_databases()
    call logi('Finished reading databases!')

    print *, ''
    call logi('Importing cell information...')
    call import_cell_info(cell, default_wtable_z)
    opts%tot_cells = size(cell)
    call initialize_pond_thresholds(opts%tot_cells)
    call import_water_network(water_nodes, network_links)
    call build_irrigation_units(cell, water_nodes, network_links, irrigation_units)
    call import_iu_turns(irrigation_units)
    call find_parallelization_order(water_nodes, network_links, irrigation_units, parallelization)
    call configure_control_cell_simulation(irrigation_units)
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
        expected_dates = build_date_strings(opts%start_date, opts%sim_length)
        wtab_ts = import_time_series(opts%sim_length, opts%tot_cells, paths%wtab_fold, paths%wtable, arg%reckless, &
                                   & expected_dates)
        call logi('Water table time series successfully imported!')
    end if

    print *, ''
    call logi('Setting initial moisture condition...')
    call set_initial_moisture_condition(soil, cell)
    call logi('Initial moisture condition successfully set!')

    print *, ''
    call logi('Importing decision tables...')
    call import_decision_tables(paths%dtbls)
    call logi('Decision tables successfully imported!')

    if (opts%needs_warmup) call pad_data_for_warmup(w_ts, c_ts, wtab_ts, water_nodes, irrigation_units)

    call set_starting_crops(cell, w_ts%temp_max, w_ts%temp_min, c_ts)
    if (opts%use_water_availability) then
        call prepare_output_files(cell, network_links)
    else
        call prepare_output_files(cell)
    end if

    print *, ''
    call logi("Simulation initialization complete!")
end subroutine initialize_standalone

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
    if (allocated(iu_supply_m3)) deallocate(iu_supply_m3)

    allocate(h_irr_day(opts%tot_cells))
    allocate(iu_supply_m3(size(irrigation_units)))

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
    integer :: d
    integer(kind=8) :: cell_clock_start, pass_clock_start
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

    call switch_yearly_cell_info(cell, year)
    date = get_date_string(year, doy)
    iu_supply_m3 = 0._rk

    call system_clock(cell_clock_start)

    ! Decides whether order of cell resolution matters and calls the appropriate subroutine for today
    if (opts%sim_mode == 0 .or. .not. is_in_irrigation_season(year, doy) .or. .not. opts%use_water_availability) then
        if (opts%simulate_control_cells_only) then
            call run_day_parallel_subset(d, doy, date, w_ts, c_ts, soil, cell, h_irr_day, opts%control_cells)
        else
            call run_day_parallel(d, doy, date, w_ts, c_ts, soil, cell, h_irr_day)
        end if
    else
        call run_day_sequential(d, doy, date, w_ts, c_ts, soil, cell, h_irr_day, water_nodes, &
                              & network_links, irrigation_units, parallelization, iu_supply_m3)
    end if

    cell_by_cell_time_s = cell_by_cell_time_s + time_since_start(cell_clock_start)

    if (.not. warming_up .or. opts%print_warmup) then
        if (opts%use_water_availability) then
            call compute_network_flows(water_nodes, network_links, irrigation_units, d, iu_supply_m3, q_link_flow)
        end if

        call system_clock(pass_clock_start)
        if (opts%use_water_availability) then
            call pass_outputs(d, date, w_ts, c_ts, soil, cell, h_irr_day, network_links, q_link_flow)
        else
            call pass_outputs(d, date, w_ts, c_ts, soil, cell, h_irr_day)
        end if
        pass_outputs_time_s = pass_outputs_time_s + time_since_start(pass_clock_start)
    end if

    current_day = current_day + 1
    call update_doy(doy, year, warming_up)
end subroutine run_one_day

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

    call get_sim_duration(opts%tot_cells, opts%sim_length + opts%warmup_days, clock_start, &
                        & exec_time_string, exec_time_ms_std)
    exec_time_s = time_since_start(clock_start)
    print *, ''
    call logi("Simulation complete!")
    call logi("It took "//exec_time_string//" (hh:mm:ss; includes pauses).")
    call logi("i.e. "//itop(int(exec_time_ms_std))//"ms per cell per year.")
    call logi("initialization: "//trim(percent_string(initialization_time_s, exec_time_s))//" of total runtime.")
    call logi("cell_by_cell: "//trim(percent_string(cell_by_cell_time_s, exec_time_s))//" of total runtime.")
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
