! todo: which functions can be declared as pure?
program main
    use mod_initialization, only: initialize_sim, weather_time_series, crop_time_series, soil_status, cell_info
    use mod_sim_loop, only: execute_sim_loop
    use mod_outputfiles, only: print_outputs
    use mod_utility, only: ftoa, rk
    implicit none
    type(weather_time_series) :: weather
    type(crop_time_series) :: crop
    type(soil_status), allocatable :: soil(:)
    type(cell_info), allocatable :: cell(:)
    integer :: start, end, rate
    ! Imports files and initialize variables
     
    call system_clock(start, count_rate=rate)

    call initialize_sim(weather, crop, soil, cell)

    ! Actually runs the simulation
    call execute_sim_loop(weather, crop, soil, cell)

    ! Prints final condition on screen - writing to file as of now pertains to execute_sim_loop 
    !                                    (files are kept open throughout the simulation, and filled day by day)
    call print_outputs(soil)

    call system_clock(end, count_rate=rate)

    print *, "Program execution completed! It took", ftoa(real(end-start, kind = rk)/real(rate, kind = rk)), "seconds."


end program main