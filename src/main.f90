program main
use mod_initialization, only: initialize_sim, soil_status, cell_info
use mod_cropcoeff, only: crop_time_series
use mod_sim_loop, only: execute_sim_loop
use mod_output, only: print_outputs
use mod_utility, only: ftoa, rk
use mod_weather, only: weather_time_series
implicit none

    type(weather_time_series) :: weather_ts
    type(crop_time_series) :: crop_ts
    type(soil_status), allocatable :: soil_st(:)
    type(cell_info), allocatable :: cell_i(:)
    integer :: start, end, rate
    real(rk) :: time
    character(len=11), parameter :: build_date = "__DATE__"
    character(len=8),  parameter :: build_time = "__TIME__"

    call system_clock(start, count_rate=rate)

    print *, ''
    print *, "==================================================================="
    print *, "                    IdrAgra v3 alpha - Welcome!                    "
    print *, "==================================================================="
    print *, ''

    print *, "Compiled on ", trim(__DATE__), " at ", trim(__TIME__)
    print *, ''
    print *, "This is a work in progress, and may not work as expected."
    print *, "Bugs? Issues? Suggestions? Let me know at paolo.soffietti@unimi.it"

    print *, ''
    print*, "==================================================================="
    print*, "                    Initializing simulation...                     "
    print*, "==================================================================="
    print *, ''

    ! Imports files and initialize variables
    call initialize_sim(weather_ts, crop_ts, soil_st, cell_i)

    print *, ''
    print*, "==================================================================="
    print*, "                    Beginning simulation loop...                   "
    print*, "    (input files are no longer needed and may be edited freely)    "
    print*, "==================================================================="
    print *, ''

    ! Actually runs the simulation + prints output files, which are kept open throughout the simulation
    call execute_sim_loop(weather_ts, crop_ts, soil_st, cell_i)

    print *, ''
    print*, "==================================================================="
    print*, "                     Finalizing simulation...                      "
    print*, "==================================================================="
    print *, ''

    ! Prints final condition on screen
    call print_outputs(soil_st)

    ! Prints execution time
    call system_clock(end, count_rate=rate)
    time = real(end - start, kind = rk)/real(rate, kind = rk)

    print *, ''
    print *, "Program execution completed! It took", ftoa(time), "seconds."
    if (time < 1) print *, "Woah! That was super fast."

end program main