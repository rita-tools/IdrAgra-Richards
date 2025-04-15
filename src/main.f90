! succesfully compiled in MINGW64 using the following line:
! gfortran -o testv3.exe mod_utility.f90, mod_spacetime.f90, mod_initialization.f90, mod_soilbalance.f90, mod_outputfiles.f90, mod_sim_loop.f90, main.f90
program main
    use mod_initialization, only: initialize_sim, weather_time_series, crop_time_series, soil_status
    use mod_sim_loop, only: execute_sim_loop
    use mod_outputfiles, only: print_outputs
    implicit none
    type(weather_time_series) :: weather_ts
    type(crop_time_series) :: crop_ts
    type(soil_status), allocatable :: soil_stat(:)  !soil_stat(cell_id)

    call initialize_sim(weather_ts, crop_ts, soil_stat)

    call execute_sim_loop(weather_ts, crop_ts, soil_stat)

    call print_outputs(soil_stat)

    print *, "Program execution completed"

end program main