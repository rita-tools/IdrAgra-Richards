! succesfully compiled in MINGW64 using the following line (todo: makefile!):
! gfortran -o testv3.exe mod_utility.f90, mod_spacetime.f90, mod_initialization.f90, mod_soilbalance.f90, mod_outputfiles.f90, mod_sim_loop.f90, main.f90
program main
    use mod_initialization, only: initialize_sim, weather_time_series, crop_time_series, soil_status, options ! using global variable "options"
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

! VARIABILI GLOBALI
! 1. impostazioni della simulazione (e.g. date di inizio e fine, preferenze utente...)


! NON renderei globali variabili legate alla singola cella di simulazione (e.g. meteo, variabili colturali)


! Struttura date: 
!   - L'UTENTE inserisce dati meteo ed eventi basandosi su DATE (giorno, mese, anno)
!   - IL MODELLO: le trasforma in anno + doy
