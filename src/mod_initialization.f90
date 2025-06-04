! This module contains procedures to read various input data.
! It also contains most derived types and global variables that are used in other modules.
module mod_initialization
use mod_spacetime, only: get_sim_length, date, fill_date
use mod_utility, only: rk, ftoa, itoa, no_value
use mod_cn_table, only: write_cn_table
!use mod_cropcoeff, only: launch_cropcoeff
implicit none
private
public :: initialize_sim, options, cell_info, weather_time_series, crop_time_series, soil_status &
        & , soil_layer_status, soil_db, io_units, irr_db, cn_table, crop_db, irr_schedule

type cell_info
    integer :: soil_id                  ! Used to look up soil_db (soil parameters are indexed accordingly)
    integer :: landuse_id               ! Used to look up crop_list, which is then used to build crop_ts%crop_id (todo: implement)
    integer :: district_id              ! not yet implemented. todo. 
    integer :: irr_method               ! 1=Surface, 2=Sprinkler, 3=Micro, 4=Flood. Used to look up irr_db
    real(rk) :: slope                   ! [m/m]
end type

type parameters
    real(rk) :: brooks_fit = 10.0 ! todo: actually depends on soil parameters - eventually move to soil_db, or calculate on the go
    real(rk) :: kc_min = 0.15     ! FAO recommends between 0.15 and 0.20. Could be set equal to kc_ini for each crop (crop_db).
    real(rk) :: signif_rain = 3   ! FAO56 recommends 3-4 mm
end type
type simulation_options
    integer :: sim_mode = 1       ! 1 = need mode, 4 = scheduled irrigation. Other modes yet to be implemented.
    logical :: dynamic_rasters, hourly_data
    logical :: eu_date            ! if .true., dates are written in dd/mm/yyyy format (instead of mm/dd/yyyy)
    type(date) :: start_date, end_date
    integer :: sim_length
    integer :: tot_cells, max_profiles
    integer :: n_iterations = 20  ! max number of soil balance iterations for each layer
    real(rk):: h_converg = 0.0001 ! steady state is assumed to have been reached when the difference between soil water in two consecutive iterations is smaller than this value
    integer :: fc_days = 4        ! number of days to use in precipitation forecast (excluding current day) ! todo: should this be a crop parameter?
    type(parameters) :: param ! todo: consider moving outside of options (although it would mean having two global variables instead of one)
end type

type weather_time_series  ! each variable is a 2d array (day of simulation, cell)
    real(rk), allocatable :: hum_max (:,:)
    real(rk), allocatable :: hum_min (:,:)
    real(rk), allocatable :: temp_max (:,:)
    real(rk), allocatable :: temp_min (:,:)
    real(rk), allocatable :: rad (:,:)
    real(rk), allocatable :: wind (:,:)
    real(rk), allocatable :: h_rain (:,:)
end type

type crop_time_series     ! each variable is a 2d array (day of simulation, cell)
    integer, allocatable :: id (:,:)
    real(rk), allocatable :: root_z (:,:)
    real(rk), allocatable :: et0 (:,:) ! todo: move to weather_time_series, since this only depends on weather
    real(rk), allocatable :: kcb (:,:)
    real(rk), allocatable :: lai (:,:)
    real(rk), allocatable :: height (:,:)
    integer, allocatable :: cn_input_pheno (:,:)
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

type soil_properties_database ! profiles should be indexed correctly so that they match the soil_status%id
                              ! example call: ksat = soil_db(soil_stat%id)%ksat(layer)
    integer :: num_layers
    real(rk), allocatable :: thickness(:) ! thickness of the layer (mm)
    real(rk), allocatable :: k_sat(:)
    real(rk), allocatable :: t_sat(:)
    real(rk), allocatable :: t_fc(:)
    real(rk), allocatable :: t_wp(:)
    real(rk), allocatable :: t_res(:)
    integer :: cn_group ! A=1, B=2, C=3, D=4
end type

type crop_properties_database
    integer :: cn_class      ! 1 = bare soil, 2 = row crops, 3 = small grains, ...
    real(rk) :: p_raw        ! 
    real(rk) :: root_distrib ! If 0, roots are distributed uniformly throughout the root depth. If > 0, upper layers have exponentially more roots. !todo: consider adding a second parameter, that reduces root density in the very top layer (e.g 50 mm)
    real(rk) :: lai_max
    real(rk) :: a_intercept
    real(rk) :: sow_date_min
    real(rk) :: sow_temp
    real(rk) :: sow_delay_max
    real(rk) :: harv_date_max
    logical :: is_winter_crop
    real(rk), allocatable :: gdd_prog(:)    ! GDD thresholds used to simulate lai, kcb, height and root depth progression.
    real(rk), allocatable :: lai_prog(:)    ! lai values (m/m) at each GDD threshold
    real(rk), allocatable :: kcb_prog(:)    ! kcb values at each GDD threshold
    real(rk), allocatable :: height_prog(:) ! height (m) at each GDD threshold
    real(rk), allocatable :: root_z_prog(:) ! root depth (m) at each GDD threshold
!    real(rk) :: wat_prod ! water productivity (kg/m3) - not yet implemented
!    real(rk) :: ky       ! sensitivity of yield to water stress (not yet implemented)
end type

type irrigation_methods_database
    integer :: id                           ! 1=Surface, 2=Sprinkler, 3=Micro, 4=Flood
    logical :: above_canopy                 ! If .true., irrigation water can be intercepted by vegetation.
    real(rk) :: fw                          ! fraction of soil surface that is wet during irrigation
    real(rk), dimension(24) :: irr_hours    ! fraction of daily irrigation that is delivered each hour of the day
    real(rk) :: trigger                     ! fraction of RAW that needs to be depleted for irrigation to begin
    real(rk) :: eff                         ! estimated ratio between evapotranspirable water and irrigation amount. 
                                              ! The lower it is, the more water the model will apply.
                                              ! e.g. to increase soil mositure by 50 mm, if eff=0.8, the model will apply 50/0.8=62.5 mm.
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
type(soil_properties_database), allocatable :: soil_db(:)
type(crop_properties_database), allocatable :: crop_db(:)
type(irrigation_methods_database), allocatable :: irr_db(:)
type(irrigation_schedule), allocatable :: irr_schedule
type(inout_units) :: io_units
integer, allocatable :: cn_table(:,:,:)

contains

subroutine initialize_sim(weather, crop, soil, cell)
    type(weather_time_series), intent(out) :: weather
    type(crop_time_series), intent(out) :: crop
    type(soil_status), allocatable, intent(out) :: soil(:)
    type(cell_info), allocatable, intent(out) :: cell(:)

    ! todo: which of these subroutines can be converted to functions?
    call read_user_options()                  ! reads and stores simulation mode, start and end date, dynamic_rasters(boolean)... 
    cell = import_cell_info() 
    options%tot_cells = size(cell)
    call read_weather_ts(weather)             ! reads and stores weather time series
    call read_crop_ts(crop)                   ! reads and stores crop-related time series (todo: implement cropcoeff's calculations)
    soil_db = import_soil_db()
    call import_crop_db(crop_db) ! needs to be a subroutine to pass the zero index allocation properly. Consider changing import_soil_db to a subroutine aswell, for consistency.
    irr_db = import_irr_db()
    cn_table = write_cn_table()
    call set_default(soil, cell)
!    call add_events()
    call open_output_files()
    print *, "Simulation initialization complete."

!    call launch_cropcoeff(weather, cell, crop, options%start_date)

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
    options%max_profiles = 100
    options%eu_date = .false.
    print *, 'User options succesfully imported! simulation length is', itoa(options%sim_length), 'days.'
end subroutine read_user_options

subroutine read_weather_ts(weather_ts)
    type(weather_time_series), intent(out) :: weather_ts

    character(len=128) :: weather_folder = 'Input/Weather/'

    character(len=32) :: temp_max_file = 'temp_max.txt'
    character(len=32) :: temp_min_file = 'temp_min.txt'
    character(len=32) :: hum_max_file = 'hum_max.txt'
    character(len=32) :: hum_min_file = 'hum_min.txt'
    character(len=32) :: rad_file = 'rad.txt'
    character(len=32) :: wind_file = 'wind.txt'
    character(len=32) :: rain_file = 'rain.txt'

    weather_ts%temp_max = import_time_series(weather_folder, temp_max_file)
    weather_ts%temp_min = import_time_series(weather_folder, temp_min_file)
    weather_ts%hum_max = import_time_series(weather_folder, hum_max_file)
    weather_ts%hum_min = import_time_series(weather_folder, hum_min_file)
    weather_ts%rad = import_time_series(weather_folder, rad_file)
    weather_ts%wind = import_time_series(weather_folder, wind_file)
    weather_ts%h_rain = import_time_series(weather_folder, rain_file)

    print *, 'Weather time series succesfully imported!'
end subroutine read_weather_ts

subroutine read_crop_ts(crop_ts)
    type(crop_time_series), intent(out) :: crop_ts

    character(len=128) :: crop_folder = 'Input/Crop/'

    character(len=32) :: id_file = 'crop_id.txt'
    character(len=32) :: root_depth_file = 'root_depth.txt'
    character(len=32) :: et0_file = 'et0.txt'
    character(len=32) :: kcb_file = 'kcb.txt'
    character(len=32) :: lai_file = 'lai.txt'
    character(len=32) :: height_file = 'height.txt'
    character(len=32) :: cn_input_pheno_file = 'CNvalue.txt'

    crop_ts%id = int(import_time_series(crop_folder, id_file))
    crop_ts%root_z = import_time_series(crop_folder, root_depth_file)
    crop_ts%et0 = import_time_series(crop_folder, et0_file)
    crop_ts%kcb = import_time_series(crop_folder, kcb_file)
    crop_ts%lai = import_time_series(crop_folder, lai_file)
    crop_ts%height = import_time_series(crop_folder, height_file)
    crop_ts%cn_input_pheno = int(import_time_series(crop_folder, cn_input_pheno_file))
    crop_ts%cn_input_pheno = 1
    print *, 'Note: hydrologic condition used for CN calculation is set to 1 ("good") for every day and crop.'
    where (crop_ts%kcb > 0.0 .and. crop_ts%kcb < options%param%kc_min) ! todo: find a prettier way to make sure kcb is never lower than kc_min?
        crop_ts%kcb = options%param%kc_min
    end where
    print *, 'Note: kcb values > 0 and <', ftoa(options%param%kc_min), 'were set to', trim(ftoa(options%param%kc_min)), '.' 
    ! todo: eventually decide whether kcb should be allowed to be lower than kc_min (even for bare soil: see FAO56)
    where (crop_ts%lai < 0.0)
        crop_ts%lai = 0.0
    end where
    where (crop_ts%height < 0.0)
        crop_ts%height = 0.0
    end where
    where (crop_ts%root_z < 0.0)
        crop_ts%root_z = 0.0
    end where
    print *, 'Crop time series succesfully imported!'
end subroutine read_crop_ts

! reads a txt file (with header) contaning an input time series (e.g. temp_max.txt, LAI.txt).
! Assumes that output_variable is a fixed array with sim_length and tot_cells as dimensions
! (this means it only works correctly for daily variables! For hourly, implement options%sim_length*24)
function import_time_series(path, file_name) result(output_variable)
    character(len=*), intent(in) :: path, file_name
    real(rk), allocatable :: output_variable (:,:)
    integer :: unit, iostat, i
    character(160) :: full_path
    full_path = trim(path)//trim(file_name)

    open (newunit=unit, file=full_path, status="old", action="read", iostat=iostat)
    if (iostat /= 0) then
        print *, "Couldn't open file: ", file_name," in folder ", path,". Terminating..."
        stop
    end if
    read(unit, *) !skips a line (header)

    allocate(output_variable(options%sim_length, options%tot_cells)) !todo? consider allocating more space to allow weather forecasting after end date
                                                                     ! i.e., options%sim%length + options%fc_days
    do i = 1, options%sim_length
        read(unit, *, iostat=iostat) output_variable(i, :) ! copy the entire row of the file into row "i" of the array
        if (iostat /= 0) then
            print *, "unexpectedly reached the end of file: ", file_name, ". Check that it covers the entire simulation period, "
            print *, "i.e., from ", options%start_date%doy, options%start_date%year, " to ", options%end_date%doy, options%end_date%year
            print *, "Terminating..."
            stop
        end if
    end do
    close (unit)
end function import_time_series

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

function import_soil_db() result(db)
    type(soil_properties_database), allocatable :: db(:)
    integer :: unit, iostat, i, num_soils = 0
    integer, allocatable :: id_list(:), n_layers(:)
    integer :: soil_id, layer, soil
    real(rk) :: thickness, ksat, t_sat, t_fc, t_wp, t_res
    character(len=64) :: path = 'Input/Soil/'
    character(len=64) :: file_name = 'profiles_db.txt'
    character(len=128) :: full_path

    full_path = trim(path)//trim(file_name)
    open (newunit=unit, file=full_path, status="old", action="read", iostat=iostat)
    if (iostat /= 0) then
        print *, "Couldn't open file: ", file_name, " in folder ", path, ". Terminating..."
        stop
    end if

    ! First pass: counts instances and allocates memory
    read(unit, *)    ! Skip header
    allocate(id_list(options%max_profiles), n_layers(options%max_profiles))
    n_layers = 0
    do
        read(unit, *, iostat=iostat) soil_id, layer, thickness, ksat, t_sat, t_fc, t_wp, t_res
        if (iostat /= 0) exit
        soil = no_value
        do i = 1, num_soils
            if (id_list(i) == soil_id) then
                soil = i
                exit
            end if
        end do
        if (soil == no_value) then  ! New soil_id found
            num_soils = num_soils + 1
            id_list(num_soils) = soil_id
            n_layers(num_soils) = 1
        else
            n_layers(soil) = n_layers(soil) + 1
        end if
    end do
    allocate(db(num_soils))
    do i = 1, num_soils
        db(i)%num_layers = n_layers(i)
        allocate(db(i)%thickness(n_layers(i)))
        allocate(db(i)%k_sat(n_layers(i)))
        allocate(db(i)%t_sat(n_layers(i)))
        allocate(db(i)%t_fc(n_layers(i)))
        allocate(db(i)%t_wp(n_layers(i)))
        allocate(db(i)%t_res(n_layers(i)))
    end do

    rewind(unit)  ! Second pass: stores data
    read(unit, *)  ! Skip header
    do
        read(unit, *, iostat=iostat) soil_id, layer, thickness, ksat, t_sat, t_fc, t_wp, t_res
        if (iostat /= 0) exit
        
        ! Find corresponding soil index (matching order in `id_list(:)`) 
        soil = no_value
        do i = 1, num_soils
            if (id_list(i) == soil_id) then
                soil = i
                exit
            end if
        end do
        
        if (soil /= no_value .and. layer <= db(soil)%num_layers) then
            db(soil)%thickness(layer) = thickness
            db(soil)%k_sat(layer)  = ksat
            db(soil)%t_sat(layer) = t_sat
            db(soil)%t_fc(layer)  = t_fc
            db(soil)%t_wp(layer)  = t_wp
            db(soil)%t_res(layer) = t_res
        end if
    end do
    do i = 1, num_soils
        db(i)%cn_group = 2 ! todo: add calculation, or read from file
    end do
    print *, 'Soil database successfully imported!'
    print *, itoa(num_soils), 'soil profiles were found, for a total of', itoa(sum(n_layers)), 'layers.'
    deallocate(id_list, n_layers)
end function import_soil_db

subroutine import_crop_db(db)  ! todo: tidy up
    type(crop_properties_database), allocatable :: db(:)
    integer :: unit, iostat, i, id, max_id, cn_class
    character(len=64) :: path = 'Input/Crop/'
    character(len=64) :: file_name = 'crop_parameters.txt'
    character(len=128) :: full_path
    real(rk) :: p_raw, root_distrib, lai_max, a
    character(len=128) :: dummy

    ! Determine the maximum crop id to allocate the array
    full_path = trim(path)//trim(file_name)
    open(newunit=unit, file=full_path, status="old", action="read", iostat=iostat)
    if (iostat /= 0) then
        print *, "Couldn't open file: ", file_name, " in folder ", path, ". Terminating..."
        stop
    end if
    max_id = 0
    read(unit, '(A)', iostat=iostat) dummy  ! Skip header
    do
        read(unit, *, iostat=iostat) dummy, id, cn_class, p_raw, root_distrib, lai_max, a
        if (iostat /= 0) exit
        if (id > max_id) max_id = id
    end do
    allocate(db(0:max_id)) ! Array is zero-indexed to allow for bare soil (id=0)
    ! Initialize all entries to default values
    do i = 1, max_id
        db(i)%p_raw = no_value
        db(i)%root_distrib = no_value
        db(i)%lai_max = no_value
        db(i)%cn_class = no_value
        db(i)%a_intercept = no_value
    end do
    ! Second pass: Read the crop data and store it in the correct position
    rewind(unit)
    read(unit, '(A)', iostat=iostat) dummy  ! Skip header
    do
        read(unit, *, iostat=iostat) dummy, id, cn_class, p_raw, root_distrib, lai_max, a
        if (iostat /= 0) exit
        if (id >= 1 .and. id <= max_id) then
            db(id)%p_raw = p_raw
            db(id)%root_distrib = root_distrib
            db(id)%lai_max = lai_max
            db(id)%cn_class = cn_class
            db(id)%a_intercept = a
        else
            print *, "Warning: Invalid crop id ", id, " found in file. Skipping..."
        end if
    end do
    close(unit)
    print *, "Crop database successfully imported!"
    print *, itoa(max_id), 'crops were found, excluding default condition (bare soil).'
    db(0)%cn_class = 1; db(0)%p_raw = 0.5; db(0)%root_distrib = 0.0; db(0)%lai_max = 0.0; db(0)%a_intercept = 0.0 ! default values for bare soil
    crop_db = db
end subroutine import_crop_db

function import_irr_db() result (db) ! todo: actually read from file. Order entries so that id 1 is in position 1 of the array, and so on.
    type(irrigation_methods_database), allocatable :: db(:)
    allocate(db(1))
    db(1)%id = 1
    db(1)%above_canopy = .false.
    db(1)%fw = 1
    db(1)%irr_hours=[0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0.333, 0.334, 0.333, 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0.]
    db(1)%trigger = 0.5
    db(1)%eff = 0.6
end function import_irr_db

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