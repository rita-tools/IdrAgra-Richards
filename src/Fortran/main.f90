! CODING CONVENTIONS

! choose readability over efficiency. The model must be as easily maintainable as possible.

! variables and procedures (functions/subroutines) are lowercase-only
! modules share the "mod_" prefix

! t_ always refers to volumetric water content (theta, e.g. t_sat).
!   Temperature is instead referred to as "temp".

! h_ always refers to mm of water (e.g. h_lyr).
!   Hourly variables are instead referred to as "_24".

! VARIABLES ACCESSIBILITY

! Global variables are acceptable in order to reduce clutter when calling procedures.
! Currently used global variables are (Sep 2025):
!   1- simulation settings:     pars%, opts%, paths%                            they mostly come from the idragraparameters.txt file
!   2- command line arguments:  arg%
!   3- "databases*":            crop_db%, irr_db%, soil_db%, land_db%           *i.e. crop/irr. methods/soil/landuse parameters storages; todo: consider renaming
!   4- technical:               delimiter (\\ or /), os, VERSION
! Upated: global variables increased after switching to library version (Nov 2025)

! Other variables can be public at the module level if they're used extensively in that module, but not elsewhere
!   (e.g. cn_table in mod_runoff.f90, dtbls in mod_decision_tables.f90)

! Aside from these cases, variables should be explicitly passed to procedures.

program main
use mod_technical ! for some reason using "only: VERSION" doesn't compile, although other modules work fine doing that. todo: investigate
use mod_utility, only: rk, itop, pause_and_stop, get_sim_duration
use mod_interop_init, only: initialize_sim, print_parameters, print_initial_condition, pad_data_for_warmup
use mod_crop, only: crop_time_series, set_starting_crops
use mod_sim_loop, only: run_one_day
use mod_output, only: print_final_condition, prepare_output_files, close_output_files
use mod_weather, only: weather_time_series
use mod_settings, only: arg, look_for_command_arguments, print_arguments_help, opts
use mod_soil, only: soil_status
use mod_cell, only: cell_information
use mod_technical, only: init_fp
use mod_logger, only: log_info, log_level, logi, loge, logw
implicit none

    type(weather_time_series) :: weather_ts
    type(crop_time_series) :: crop_ts
    type(soil_status), allocatable :: soil_st(:)
    type(cell_information), allocatable :: cell_i(:)
    integer(kind=8) :: clock_start ! 64-bit integer (kind=8) is the best practice for system_clock arguments
    character(len=8) :: exec_time_string
    real(rk) :: exec_time_ms_std

    call system_clock(clock_start)
    call init_fp()

    print *, ''
    print *, "======================================================================="
    print *, "                      IdrAgra v3 alpha - Welcome!                      "
    print *, "======================================================================="
    print *, ''

    print *, "You are running version ", VERSION, ", compiled on ", trim(__DATE__) ! obtained through -cpp preprocessing
    print *, ''
    print *, "This is a work in progress, and might not work as expected."
    print *, "Bugs? Issues? Suggestions? Let me know at paolo.soffietti@unimi.it"

    if (VERSION == "unknown") then
        print *, ''
        print *, "Release version is unknown. If you compiled the code yourself, doublecheck the Makefile."
    end if

    log_level = log_info ! default log level

    ! Looks for command line arguments and stores them in global variable 'arg'
    call look_for_command_arguments()
    if (arg%help) call print_arguments_help

    print *, ''
    print*, "======================================================================="
    print*, "                      Initializing simulation...                       "
    print*, "======================================================================="
    print *, ''

    ! Imports files and initializes variables
    call initialize_sim(weather_ts, crop_ts, soil_st, cell_i)

    ! Pads data for warmup period if needed
    if (opts%needs_warmup) call pad_data_for_warmup(weather_ts, crop_ts)

    ! Runs a barebones version of update_crop_status to have a reasonable crop status on the first day of simulation
    call set_starting_crops(cell_i, weather_ts%temp_max, weather_ts%temp_min, crop_ts)

    ! Opens all output files needed for this simulation
    call prepare_output_files(cell_i)

    if (arg%preview) then
        call print_parameters()        ! prints most parameters on screen
!        call debug_decision_tables()
        call print_initial_condition() ! prints starting condition for control cells on screen
    end if

    print *, ''
    call logi("Simulation initialization complete.")
    if (arg%preview) call wait_for_input()

    print *, ''
    print*, "======================================================================="
    print*, "                      Beginning simulation loop...                     "
    print*, "      (input files are no longer needed and may be edited freely)      "
    print*, "======================================================================="
    print *, ''

    ! Actually runs the simulation (including warmup) + fills output files
    call run_one_day(weather_ts, crop_ts, soil_st, cell_i)

    print *, ''
    print*, "======================================================================="
    print*, "                       Finalizing simulation...                        "
    print*, "======================================================================="
    print *, ''

    call close_output_files()

    ! Prints final condition for selected cells on screen
    if (.not. arg%succint) call print_final_condition(soil_st)

    ! Calculates and prints execution times
    call get_sim_duration(opts%tot_cells, opts%sim_length+opts%warmup_days, clock_start, exec_time_string, exec_time_ms_std)
    print *, ''
    call logi("Simulation complete!")
    call logi("It took "//exec_time_string//" (hh:mm:ss; includes pauses).")
    call logi("i.e."//itop(int(exec_time_ms_std))//"ms per cell per year.")

    ! Waits for user input before closing
    call pause_and_stop()

end program main