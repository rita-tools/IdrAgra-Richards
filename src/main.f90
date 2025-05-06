! succesfully compiled in MINGW64 using the following line:
! gfortran -o testv3.exe mod_utility.f90, mod_spacetime.f90, mod_initialization.f90, mod_soilbalance.f90, mod_outputfiles.f90, mod_sim_loop.f90, main.f90
program main
    use mod_initialization, only: initialize_sim, weather_time_series, crop_time_series, soil_status, cell_info
    use mod_sim_loop, only: execute_sim_loop
    use mod_outputfiles, only: print_outputs
    implicit none
    type(weather_time_series) :: weather
    type(crop_time_series) :: crop
    type(soil_status), allocatable :: soil(:)
    type(cell_info), allocatable :: cell(:)

    ! Imports files and initialize variables
    call initialize_sim(weather, crop, soil, cell)

    ! Actually runs the simulation
    call execute_sim_loop(weather, crop, soil, cell)

    ! Prints final condition on screen - writing to file as of now pertains to execute_sim_loop (files are kept open throughout the simulation, and filled day by day)
    !call print_outputs(soil)

    print *, "Program execution completed!"

end program main