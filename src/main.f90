program main
use mod_initialization, only: initialize_sim, soil_status, cell_info
use mod_cropcoeff, only: crop_time_series
use mod_sim_loop, only: execute_sim_loop
use mod_output, only: print_outputs
use mod_utility, only: ftoa, rk
use mod_weather, only: weather_time_series
implicit none

    type(weather_time_series) :: weather
    type(crop_time_series) :: crop
    type(soil_status), allocatable :: soil(:)
    type(cell_info), allocatable :: cell(:)
    integer :: start, end, rate
    real(rk) :: time

    print *, "IdrAgra v3 alpha - beginning simulation..."

    call system_clock(start, count_rate=rate)

    ! Imports files and initialize variables
    call initialize_sim(weather, crop, soil, cell)

    ! Actually runs the simulation + prints output files, which are kept open throughout the simulation
    call execute_sim_loop(weather, crop, soil, cell)

    ! Prints final condition on screen
    call print_outputs(soil)

    ! Prints execution time
    call system_clock(end, count_rate=rate)
    time = real(end - start, kind = rk)/real(rate, kind = rk)

    print *, "Program execution completed! It took", ftoa(time), "seconds."
    if (time < 1) print *, "Woah! That was fast."

    call execute_command_line("pause")  ! eventually remove

end program main