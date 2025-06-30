! This module contains procedures to read various input data.
! It also contains most derived types and global variables that are used in other modules.
module mod_initialization
use mod_spacetime, only: get_sim_length, date, fill_date
use mod_utility, only: rk, ftoa, itoa, no_value, atoi, get_os_information, VERSION
use mod_cn_table, only: write_cn_table
use mod_databases, only: import_databases, soil_db
use mod_cropcoeff, only: crop_time_series, launch_cropcoeff
use mod_weather, only: weather_time_series, read_weather_ts, calc_et0
use mod_settings, only: options, params, paths, read_user_options, arg
implicit none
private
public :: initialize_sim, options, cell_info, soil_status, soil_layer_status, io_units, irr_schedule &
        & , print_initial_condition, print_parameters

type cell_info
    integer :: soil_id                  ! Used to look up soil_db (soil parameters are indexed accordingly)
    integer :: landuse_id               ! Used to look up crop_list, which is then used to build crop_ts%crop_id
    integer :: district_id              ! not yet implemented. todo.
    integer :: irr_method               ! 1=Surface, 2=Sprinkler, 3=Micro, 4=Flood. Used to look up irr_db
    real(rk) :: slope                   ! [m/m]
    real(rk) :: latitude                ! [?]
    real(rk) :: altitude                ! [m]
end type

type soil_layer_status
    real(rk) :: h_                        ! current water content in the layer (mm)
    real(rk) :: k_expl                    ! fraction of the layer's thickness that is explored by roots
    real(rk) :: et_frac                   ! fraction of the total ET0 for the day that should be extracted from this layer
    real(rk), dimension(24) :: h_t_24     ! layer's transpiration in the last 24 hours
    real(rk), dimension(24) :: h_perc_24  ! layer's percolation in the last 24 hours
    real(rk), dimension(24) :: h_capil_day! layer's capillary uptake in the last 24 hours
end type
type soil_status
    real(rk) :: h_pond                  ! ponding height (mm)
    real(rk) :: fw                      ! fraction of soil surface that is wet
    real(rk), dimension(24) :: h_e_24   ! evaporation in the last 24 hours
    real(rk), dimension(24) :: h_inf_24 ! infiltration in the last 24 hours
    type(soil_layer_status), allocatable :: lyr (:)
end type

! used in simulation mode 4 (todo: implement)
type irrigation_schedule
    character(len=10), allocatable :: dates(:)
    real(rk), allocatable :: h_irr(:)
end type
type(irrigation_schedule), allocatable :: irr_schedule !GLOBAL VARIABLE!

type inout_units
    integer :: out_bal
    integer :: iterations_log
    integer :: out_lyr_mm
end type
type(inout_units) :: io_units                          !GLOBAL VARIABLE!

contains

subroutine initialize_sim(weather_ts, crop_ts, soil, cell)
    type(weather_time_series), intent(out) :: weather_ts
    type(crop_time_series), intent(out) :: crop_ts
    type(soil_status), allocatable, intent(out) :: soil(:)
    type(cell_info), allocatable, intent(out) :: cell(:)
    character(len=32) :: options_file

    if (arg%custom_filename) then
        options_file = arg%options_file
    else
        options_file = 'idragra_parameters.txt'
    end if

    ! Create global variables "delimiter" ("\\" or "/") and "os" (e.g. "Windows").
    call get_os_information()

    ! reads simulation options as well as user-defined parameters
    print *, 'Reading ', trim(options_file), '...'
    call read_user_options(options_file)
    options%sim_length = get_sim_length(options%start_date, options%end_date)
    print *, trim(options_file), ' succesfully imported! Simulation length is', itoa(options%sim_length), 'days.'

    ! creates the global variables soil_db, crop_db and irr_db
    print *, ''
    print *, 'Reading databases...'
    call import_databases()
    print *, 'Finished reading databases!'

    ! imports information about each cell (soil_id, coordinates, landuse, etc.)
    print *, ''
    print *, 'Importing cell information...'
    call import_cell_info(cell)
    options%tot_cells = size(cell)
    print *, 'Found information about', itoa(options%tot_cells), 'simulation cells.'

    ! reads weather data from input files and calculates weather_ts%et0
    print *, ''
    print *, 'Importing weather time series...'
    call read_weather_ts(options%sim_length, options%tot_cells, weather_ts)
    call calc_et0(options%tot_cells, options%sim_length, options%start_date, &
                 & cell(:)%latitude, cell(:)%altitude, params%canopy_res, weather_ts)
    print *, 'Succesfully imported Weather time series.'

    ! builds crop time series (LAI, kcb...) for each cell
    print *, ''
    print *, 'Creating crop time series...'
    call launch_cropcoeff(weather_ts, cell(:)%landuse_id, cell(:)%latitude, options%start_date &
                         & , options%tot_cells, options%sim_length, params%kc_min, crop_ts)
    print *, 'Succesfully created crop time series (i.e., cropcoeff succesfully run).'
    crop_ts%root_z = 1 ! todo! this is for v2 vs v3 testing! remove after

    ! creates the global variable cn_table
    call write_cn_table() ! todo: eventually read from file, to allow user edits

    ! sets starting conditions for each cell
    print *, ''
    print *, 'Setting initial moisture conditions...'
    call set_default(soil, cell)

    ! opens output files and saves their unit numbers in the global variable io_units
    call open_all_output_files()

    print *, ''
    print *, "Simulation initialization complete."
end subroutine initialize_sim ! --> goes back to main.f90

subroutine set_default(soil_stat, cell) ! todo: a lot of variables are not initialized here. Its not really needed, but it's probably better to do it
    type(soil_status), allocatable, intent(out) :: soil_stat(:)
    type(cell_info), intent(in) :: cell(:)
    integer :: j, i, id
    allocate(soil_stat(options%tot_cells))
    do j = 1, options%tot_cells
        id = cell(j)%soil_id
        soil_stat(j)%h_pond = 0.0
        soil_stat(j)%fw = 1 ! todo: it seems that setting a low value here reduces evaporation throughout the simulation. Investigate!
        allocate(soil_stat(j)%lyr(soil_db(id)%num_layers))
        do i = 1, size(soil_stat(j)%lyr)
            soil_stat(j)%lyr(i)%h_ = soil_db(id)%thickness(i) * soil_db(id)%t_fc(i)
        end do
    end do
    print *, 'Default soil status succesfully set!'
    print *, '(each layer at its field capacity, with', ftoa(soil_stat(1)%h_pond), 'mm of ponding on top)'
end subroutine set_default

subroutine import_cell_info(cell)
    type(cell_info), allocatable, intent(out) :: cell(:)
    integer :: cell_id, soil_id, district_id, landuse_id, irr_method
    integer :: unit, iostat, i, max_cell_id, n_cells
    real(rk) :: slope, latitude, altitude
    character(len=256) :: line

    open(newunit=unit, file=paths%cell_info, status="old", action="read", iostat=iostat)
    if (iostat /= 0) then
        print *, "Couldn't open file: ", paths%cell_info, " in root folder. Terminating..."
        stop
    end if
    max_cell_id = 0
    n_cells = 0

    ! First pass: finds max cell_id and counts cells
    read(unit, '(A)', iostat=iostat) line ! skip header
    do
        read(unit, *, iostat=iostat) cell_id, soil_id, district_id, irr_method, slope, latitude, altitude
        if (iostat /= 0) exit
        if (cell_id > max_cell_id) max_cell_id = cell_id
        n_cells = n_cells + 1
    end do
    allocate(cell(max_cell_id))

    ! initializes all fields to default values
    do i = 1, max_cell_id
        cell(i)%soil_id = 0
        cell(i)%landuse_id = 0
        cell(i)%district_id = 0
        cell(i)%irr_method = 0
        cell(i)%slope = 0.0
        cell(i)%latitude = 0.0
        cell(i)%altitude = 0.0
    end do

    rewind(unit)
    read(unit, '(A)', iostat=iostat) line ! skips header
    do
        read(unit, *, iostat=iostat) cell_id, soil_id, landuse_id, district_id, irr_method, slope, latitude, altitude
        if (iostat /= 0) exit
        cell(cell_id)%soil_id = soil_id
        cell(cell_id)%district_id = district_id
        cell(cell_id)%landuse_id = landuse_id
        cell(cell_id)%slope = slope
        cell(cell_id)%latitude = latitude
        cell(cell_id)%altitude = altitude
        cell(cell_id)%irr_method = irr_method
    end do
    close(unit)
end subroutine import_cell_info

!todo: can this be moved to mod_output?
subroutine open_all_output_files()
    logical :: exists

    call open_output_file('soil_balance.txt', io_units%out_bal)
    write(io_units%out_bal, &
&'(A10, 1X, A10, 1X, A10, 1X, A10, 1X, A10, 1X, A10, 1X, A10, 1X, A10, 1X, A10, 1X, A10, 1X, A10, 1X, A10)')                    &
&'DOS', 'Date', 'Cell', 'Layer', 'Wcont.(mm)', 'Perc.(mm)', 'Tran.(mm)', 'Evap.(mm)', 'Inf.(mm)', 'Irr.(mm)', 'HPond.(mm)','rain'

    if (arg%verbose) then
        call open_output_file('iterations_log.txt', io_units%iterations_log)
        write(io_units%iterations_log, *) "date, iteration, h_new, h_old, h_og, h_perc, h_t, h_e, h_inf_pond, h_rain"
    else
        inquire(file=trim(paths%out_fold)//'iterations_log.txt', exist=exists)
        if (exists) then ! Deletes the old file if it's not going to be replaced
            call open_output_file('iterations_log.txt', io_units%iterations_log)
            close(io_units%iterations_log, status='delete')
        end if
    end if

    call open_output_file('lyr_mm.txt', io_units%out_lyr_mm)
    write(io_units%out_lyr_mm, *) "t_"
end subroutine open_all_output_files

! Opens the specified output file in "replace" mode; then, prints a header (comment line)
subroutine open_output_file(filename, unit)
    character(len=*), intent(in) :: filename
    integer, intent(out) :: unit
    character(len=256) :: header, full_path
    character(len=8)   :: date_ugly
    character(len=10)  :: time_ugly
    character(len=10)  :: date_string
    character(len=5)   :: time

    full_path = trim(paths%out_fold)//trim(filename)
    open(newunit=unit, file=full_path, status='replace', action='write')

    call date_and_time(date=date_ugly, time=time_ugly)
    if (options%eu_date) then
        date_string = date_ugly(7:8)//'/'//date_ugly(5:6)//'/'//date_ugly(1:4)
    else
        date_string = date_ugly(5:6)//'/'//date_ugly(7:8)//'/'//date_ugly(1:4)
    end if
    time = time_ugly(1:2)//':'//time_ugly(3:4)

    header = "Generated on "//date_string//" at "//time//', within project "'//trim(options%proj_name)//'", by IdrAgra '//VERSION
    write(unit, *) header
end subroutine

! Only called if arg%preview = .true.
subroutine print_parameters
    print *, "Here's the list of all the parameters that will be used in the simulation:"
    print *, "..."
    print *, "Actually this feature is yet to be implemented!"
end subroutine print_parameters

! Only called if arg%verbose = .true.
subroutine print_initial_condition
    print *, "Here's the initial condition of control cells:"
    print *, "..."
    print *, "Actually this feature is yet to be implemented!"
end subroutine print_initial_condition

end module mod_initialization