program main
use mod_utility ! for some reason using "only: VERSION, rk, ..." doesn't compile, although other modules works fine doing that. todo: investigate
use mod_initialization, only: initialize_sim, soil_status, cell_information, print_parameters, &
                            & print_initial_condition, pad_data_for_warmup
use mod_cropcoeff, only: crop_time_series
use mod_sim_loop, only: execute_sim_loop
use mod_output, only: print_final_condition, prepare_output_files
use mod_weather, only: weather_time_series
use mod_settings, only: arg, look_for_arguments, print_arguments_help, options
implicit none

    type(weather_time_series) :: weather_ts
    type(crop_time_series) :: crop_ts
    type(soil_status), allocatable :: soil_st(:)
    type(cell_information), allocatable :: cell_i(:)
    integer :: start, end, rate
    real(rk) :: time

    call system_clock(start, count_rate=rate)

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

    ! Prints execution time
    print *, ''
    call system_clock(end, count_rate=rate)
    time = real(end - start, kind = rk)/real(rate, kind = rk)
    if (time <= 100)             print *, "Program execution complete! It took", ftoa(time),      "seconds."
    if (time>100 .and. time<6000)print *, "Program execution complete! It took", ftoa(time/60),   "minutes."
    if (time >= 6000)            print *, "Program execution complete! It took", ftoa(time/3600), "hours."
    if (time < 0) print *, "There's something wrong with the system clock! The simulation is fine, though."

end program main