! This module contains procedures to read various input data.
! It also contains most derived types and global variables that are used in other modules.
module mod_initialization
use mod_spacetime, only: get_sim_length, date, fill_date
use mod_utility, only: rk, ftoa, itoa, no_value, atoi
use mod_cn_table, only: write_cn_table
use mod_databases, only: import_databases, soil_db
use mod_cropcoeff, only: crop_time_series, launch_cropcoeff
use mod_weather, only: weather_time_series, read_weather_ts, calc_et0
implicit none
private
public :: initialize_sim, options, cell_info, soil_status, soil_layer_status, io_units, irr_schedule

type cell_info
    integer :: soil_id                  ! Used to look up soil_db (soil parameters are indexed accordingly)
    integer :: landuse_id               ! Used to look up crop_list, which is then used to build crop_ts%crop_id (todo: implement)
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

type parameters
    real(rk) :: brooks_fit = 10.0 ! todo: actually depends on soil parameters - eventually move to soil_db, or calculate on the go
    real(rk) :: kc_min = 0.15     ! FAO recommends between 0.15 and 0.20. Could be set equal to kc_ini for each crop (crop_db).
    real(rk) :: signif_rain = 3   ! FAO56 recommends 3-4 mm
    real(rk) :: canopy_res = 70.039
end type
type simulation_options
    integer :: sim_mode = 1       ! 0 = no irrigation, 1 = need mode, 4 = scheduled irrigation. Other modes are yet to be implemented.
    logical :: hourly_data        ! if .true., input data is in hourly format. Not implemented; possible feature
    logical :: eu_date            ! if .true., dates are written in output in dd/mm/yyyy format (instead of mm/dd/yyyy)
    type(date) :: start_date, end_date
    integer :: sim_length
    integer :: tot_cells
    integer :: n_iterations = 20  ! max number of soil balance iterations for each layer
    real(rk):: h_converg = 0.0001 ! steady state is assumed to have been reached when the difference between soil water in two consecutive iterations is smaller than this value
    integer :: fc_days = 4        ! number of days to use in precipitation forecast (excluding current day) ! todo: should this be a crop parameter?
    type(parameters) :: param ! todo: consider moving outside of options (although it would mean having two global variables instead of one)
end type
type(simulation_options) :: options                    !GLOBAL VARIABLE!

! used in simulation mode 4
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

    ! reads simulation options as well as user-defined parameters
    call read_user_options()
    options%sim_length = get_sim_length(options%start_date, options%end_date)
    print *, 'User options succesfully imported! Simulation length is', itoa(options%sim_length), 'days.'

    ! creates the global variables soil_db, crop_db and irr_db
    print *, 'Reading databases...'
    call import_databases()
    print *, 'Finished reading databases!'

    ! imports information about each cell (soil_id, coordinates, landuse, etc.)
    call import_cell_info(cell)
    options%tot_cells = size(cell)
    print *, 'Found information about', itoa(options%tot_cells), 'simulation cells.'

    ! reads weather data from input files and calculates weather_ts%et0
    call read_weather_ts(options%sim_length, options%tot_cells, weather_ts)
    call calc_et0(options%tot_cells, options%sim_length, options%start_date, &
                 & cell(:)%latitude, cell(:)%altitude, options%param%canopy_res, weather_ts)
    print *, 'Succesfully imported Weather time series.'

    ! builds crop time series (LAI, kcb...) for each cell
    call launch_cropcoeff(weather_ts, cell(:)%landuse_id, cell(:)%latitude, options%start_date &
                         & , options%tot_cells, options%sim_length, options%param%kc_min, crop_ts)
    print *, 'Succesfully created crop time series (i.e., cropcoeff succesfully run).'
    crop_ts%root_z = 1 ! todo! this is for v2 vs v3 testing! remove after

    ! creates the global variable cn_table
    call write_cn_table() ! todo: eventually read from file, to allow user edits

    ! sets starting conditions for each cell
    call set_default(soil, cell)

    ! opens output files and saves their unit numbers in the global variable io_units
    call open_output_files()

    print *, "Simulation initialization complete."
end subroutine initialize_sim ! --> goes back to main.f90

subroutine read_user_options()
    options%start_date%day = 1; options%start_date%month = 1; options%start_date%year = 2020
    options%end_date%day = 31;  options%end_date%month = 12;  options%end_date%year = 2020
    ! uses day, month and year to get doy and weekday
    call fill_date(options%start_date)
    call fill_date(options%end_date)
    options%hourly_data = .false.
    options%eu_date = .false.
end subroutine read_user_options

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
    integer :: unit, iostat, i, cell_id, soil_id, district_id, landuse_id
    integer :: max_cell_id, n_cells
    real(rk) :: slope, latitude, altitude
    character(len=64) :: path, file_name
    character(len=128) :: full_path
    character(len=256) :: line
    ! First pass: find max cell_id and count cells
    path = 'Input/'
    file_name = 'cell_info.txt'
    full_path = trim(path)//trim(file_name)
    open(newunit=unit, file=full_path, status="old", action="read", iostat=iostat)
    if (iostat /= 0) then
        print *, "Couldn't open file: ", file_name, " in folder ", path, ". Terminating..."
        stop
    end if
    max_cell_id = 0
    n_cells = 0
    read(unit, '(A)', iostat=iostat) line ! skip header
    do
        read(unit, *, iostat=iostat) cell_id, soil_id, district_id, slope, latitude, altitude
        if (iostat /= 0) exit
        if (cell_id > max_cell_id) max_cell_id = cell_id
        n_cells = n_cells + 1
    end do
    allocate(cell(max_cell_id))
    ! Optional: initialize all fields to default values
    do i = 1, max_cell_id
        cell(i)%soil_id = 0
        cell(i)%landuse_id = 0
        cell(i)%district_id = 0
        cell(i)%irr_method = 1
        cell(i)%slope = 0.0
        cell(i)%latitude = 0.0
        cell(i)%altitude = 0.0
    end do
    rewind(unit)
    read(unit, '(A)', iostat=iostat) line ! skip header
    do
        read(unit, *, iostat=iostat) cell_id, soil_id, landuse_id, district_id, slope, latitude, altitude
        if (iostat /= 0) exit
        cell(cell_id)%soil_id = soil_id
        cell(cell_id)%district_id = district_id
        cell(cell_id)%landuse_id = landuse_id
        cell(cell_id)%slope = slope
        cell(cell_id)%latitude = latitude
        cell(cell_id)%altitude = altitude
        cell(cell_id)%irr_method = 1 !todo: move/change, needs to depend on both crop and cell
    end do
    close(unit)
end subroutine import_cell_info

subroutine open_output_files()
    open(newunit=io_units%out_bal, file='Output/soil_balance.txt', status='replace', action='write')
    write(io_units%out_bal, &
&'(A10, 1X, A10, 1X, A10, 1X, A10, 1X, A10, 1X, A10, 1X, A10, 1X, A10, 1X, A10, 1X, A10, 1X, A10, 1X, A10)')                    &
&'DOS', 'Date', 'Cell', 'Layer', 'Wcont.(mm)', 'Perc.(mm)', 'Tran.(mm)', 'Evap.(mm)', 'Inf.(mm)', 'Irr.(mm)', 'HPond.(mm)','rain'

    open(newunit=io_units%iterations_log, file='Output/iterations_log.txt', status='replace', action='write')
    write(io_units%iterations_log, *) "date, iteration, h_new, h_old, h_og, h_perc, h_t, h_e, h_inf_pond, h_rain"

    open(newunit=io_units%out_lyr_mm, file='Output/lyr_mm.txt', status='replace', action='write')
    write(io_units%out_lyr_mm, *) "t_"
end subroutine open_output_files

end module mod_initialization