! This module contains procedures to read various input data.
! It also contains most derived types and global variables that are used in other modules.
module mod_initialization
use mod_spacetime, only: get_sim_length, date, fill_date
use mod_utility, only: rk, ftoa, itoa, no_value
use mod_cn_table, only: write_cn_table
use mod_databases, only: import_databases
use mod_cropcoeff, only: crop_time_series
use mod_weather, only: weather_time_series, read_weather_ts
!use mod_cropcoeff, only: launch_cropcoeff
implicit none
private
public :: initialize_sim, options, cell_info, soil_status, soil_layer_status, io_units, cn_table, irr_schedule

type cell_info
    integer :: soil_id                  ! Used to look up soil_db (soil parameters are indexed accordingly)
    integer :: landuse_id               ! Used to look up crop_list, which is then used to build crop_ts%crop_id (todo: implement)
    integer :: district_id              ! not yet implemented. todo. 
    integer :: irr_method               ! 1=Surface, 2=Sprinkler, 3=Micro, 4=Flood. Used to look up irr_db
    real(rk) :: slope                   ! [m/m]
    real(rk) :: x_coord = no_value ! [m] x coordinate of the cell in the raster
    real(rk) :: y_coord = no_value ! [m] y coordinate of the cell in the raster
    real(rk) :: latitude
end type

type parameters
    real(rk) :: brooks_fit = 10.0 ! todo: actually depends on soil parameters - eventually move to soil_db, or calculate on the go
    real(rk) :: kc_min = 0.15     ! FAO recommends between 0.15 and 0.20. Could be set equal to kc_ini for each crop (crop_db).
    real(rk) :: signif_rain = 3   ! FAO56 recommends 3-4 mm
end type
type simulation_options
    character(len=16) :: system = 'windows'
    integer :: sim_mode = 1       ! 1 = need mode, 4 = scheduled irrigation. Other modes yet to be implemented.
    logical :: dynamic_rasters, hourly_data
    logical :: eu_date            ! if .true., dates are written in dd/mm/yyyy format (instead of mm/dd/yyyy)
    type(date) :: start_date, end_date
    integer :: sim_length
    integer :: tot_cells
    integer :: n_iterations = 20  ! max number of soil balance iterations for each layer
    real(rk):: h_converg = 0.0001 ! steady state is assumed to have been reached when the difference between soil water in two consecutive iterations is smaller than this value
    integer :: fc_days = 4        ! number of days to use in precipitation forecast (excluding current day) ! todo: should this be a crop parameter?
    type(parameters) :: param ! todo: consider moving outside of options (although it would mean having two global variables instead of one)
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

type irrigation_schedule
    character(len=10), allocatable :: dates(:)
    real(rk), allocatable :: h_irr(:)
end type

type inout_units
    integer :: out_bal
    integer :: iterations_log
    integer :: out_lyr_mm
end type

!####### GLOBAL VARIABLES #######
! DO NOT USE in modules on which this module depends (mod_spacetime, mod_utility)
type(simulation_options) :: options
type(irrigation_schedule), allocatable :: irr_schedule
type(inout_units) :: io_units
integer, allocatable :: cn_table(:,:,:)

contains

subroutine initialize_sim(weather_ts, crop_ts, soil, cell)
    type(weather_time_series), intent(out) :: weather_ts
    type(crop_time_series), intent(out) :: crop_ts
    type(soil_status), allocatable, intent(out) :: soil(:)
    type(cell_info), allocatable, intent(out) :: cell(:)

    ! reads simulation options as well as user-defined parameters
    call read_user_options()

    ! creates the global variables soil_db, crop_db and irr_db
    call import_databases(system)

    ! imports information about each cell (soil_id, coordinates, landuse, etc.)
    cell = import_cell_info() ! todo: make into a subroutine, for consistency
    options%tot_cells = size(cell)

    ! reads weather data from input files
    call read_weather_ts(options%sim_length, options%tot_cells, weather_ts)

    ! builds crop time series for each cell knowing weather and crop parameters
    call launch_cropcoeff(weather_ts, cell%landuse_id, cell%latitude, options%start_date, crop_ts)

    ! creates the global variable cn_table
    cn_table = write_cn_table() ! todo: eventually read from file, to allow user modifications

    ! sets starting conditions for each cell
    call set_default(soil, cell)

    ! opens output files and saves their unit numbers in the global variable io_units
    call open_output_files()

    print *, "Simulation initialization complete."
end subroutine initialize_sim ! --> goes back to main.f90

subroutine read_user_options()
    options%dynamic_rasters = .true.
    options%start_date%day = 1; options%start_date%month = 1; options%start_date%year = 2020
    options%end_date%doy = 31;  options%end_date%month = 12;  options%end_date%year = 2020
    ! uses day, month and year to get doy and weekday
    call fill_date(options%start_date)
    call fill_date(options%end_date)
    options%sim_length = get_sim_length(options%start_date%year, options%start_date%doy, options%end_date%year, options%end_date%doy)
    options%hourly_data = .false.
    options%eu_date = .false.
    print *, 'User options succesfully imported! simulation length is', itoa(options%sim_length), 'days.'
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

function import_cell_info() result(cell)
    type(cell_info), allocatable :: cell(:)
    integer :: unit, iostat, i
    integer :: num_cells
    character(len=64) :: path = 'Input/'
    character(len=64) :: file_name = 'cell_info.txt'
    character(len=128) :: full_path
    integer :: cell_id, soil_id, district_id
    real(rk) :: slope

    full_path = trim(path)//trim(file_name)
    open(newunit=unit, file=full_path, status="old", action="read", iostat=iostat)
    if (iostat /= 0) then
        print *, "Couldn't open file: ", file_name, " in folder ", path, ". Terminating..."
        stop
    end if

    ! First pass: counts the number of cells and allocates memory
    num_cells = 0
    read(unit, *)
    do
        read(unit, *, iostat=iostat) cell_id, soil_id, district_id, slope
        if (iostat /= 0) exit
        num_cells = num_cells + 1
    end do
    allocate(cell(num_cells))
    rewind(unit)  ! Second pass: stores data
    read(unit, *) ! skips header
    do i = 1, num_cells
        read(unit, *, iostat=iostat) cell_id, soil_id, district_id, slope
        if (iostat /= 0) exit
        cell(i)%soil_id = soil_id
        cell(i)%district_id = district_id
        cell(i)%slope = slope
        cell(i)%irr_method = 1 !todo: move/change, needs to depend on both crop and cell
    end do
    close(unit)
    print *, "Cell information successfully imported!"
end function import_cell_info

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