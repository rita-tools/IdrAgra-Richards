program main
use mod_utility ! for some reason using "only: VERSION, rk, ..." doesn't compile, although other modules works fine doing that. todo: investigate
use mod_initialization, only: initialize_sim, print_parameters, print_initial_condition, pad_data_for_warmup
use mod_crop, only: crop_time_series
use mod_sim_loop, only: execute_sim_loop
use mod_output, only: print_final_condition, prepare_output_files
use mod_weather, only: weather_time_series
use mod_settings, only: arg, look_for_arguments, print_arguments_help, options
use mod_decision_tables, only: debug_decision_tables
use mod_stray_types, only: soil_status, cell_information
use mod_technical, only: init_fp
implicit none

    type(weather_time_series) :: weather_ts
    type(crop_time_series) :: crop_ts
    type(soil_status), allocatable :: soil_st(:)
    type(cell_information), allocatable :: cell_i(:)
    integer(kind=8) :: clock_start ! 64-bit integer is the best practice for system_clock arguments
    character(len=8) :: exec_time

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

    ! Looks for command line arguments and stores them in global variable 'arg'
    call look_for_arguments()
    if (arg%help) call print_arguments_help

    print *, ''
    print*, "======================================================================="
    print*, "                      Initializing simulation...                       "
    print*, "======================================================================="
    print *, ''

    ! Imports files and initialize variables
    call initialize_sim(weather_ts, crop_ts, soil_st, cell_i)

    ! Opens all output files needed for this simulation
    call prepare_output_files(cell_i)

    ! Pads data for warmup period if needed
    if (options%needs_warmup) call pad_data_for_warmup(weather_ts, crop_ts)

    if (arg%preview) call print_parameters()        ! prints most parameters on screen
    !call debug_decision_tables()
    if (arg%verbose) call print_initial_condition() ! prints starting condition for control cells on screen

    print *, ''
    print *, "Simulation initialization complete."

    print *, ''
    print*, "======================================================================="
    print*, "                      Beginning simulation loop...                     "
    print*, "      (input files are no longer needed and may be edited freely)      "
    print*, "======================================================================="
    print *, ''

    ! Actually runs the simulation + fills output files
    call execute_sim_loop(weather_ts, crop_ts, soil_st, cell_i)

    print *, ''
    print*, "======================================================================="
    print*, "                       Finalizing simulation...                        "
    print*, "======================================================================="
    print *, ''

    ! Prints final condition for selected cells on screen
    if (.not. arg%succint) call print_final_condition(soil_st)

    ! Calculates and prints execution time
    call get_execution_time(clock_start, exec_time)
    print *, ''
    print *, "Simulation complete!"
    print *, "It took ", exec_time, " (hh:mm:ss; includes pauses)."

    ! Waits for user input before closing
    call pause_and_stop()

end program main