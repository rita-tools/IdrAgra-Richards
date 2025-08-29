module mod_initialization
use mod_spacetime, only: get_sim_length, date, fill_date, is_leap
use mod_utility, only: rk, ftoa, itoa, no_value, get_os_information, pad2d, pause_and_stop, &
                     & open_input_file, split_into_tokens, clean_whitespace
use mod_cn_table, only: import_cn_table
use mod_databases, only: import_databases, soil_db
use mod_crop, only: crop_time_series, initialize_crop_ts
use mod_weather, only: weather_time_series, read_weather_ts, calc_et0
use mod_settings, only: options, params, paths, read_user_options, arg
use mod_decision_tables, only: import_decision_tables
implicit none
private
public :: initialize_sim, options, cell_information, soil_status, soil_layer_status, irr_schedule &
        & , print_initial_condition, print_parameters, pad_data_for_warmup

type cell_information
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

contains

subroutine initialize_sim(weather_ts, crop_ts, soil, cell)
    type(weather_time_series), intent(out) :: weather_ts
    type(crop_time_series), intent(out) :: crop_ts
    type(soil_status), allocatable, intent(out) :: soil(:)
    type(cell_information), allocatable, intent(out) :: cell(:)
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
    options%warmup_days = merge(options%warmup_years*366, options%warmup_years*365, is_leap(options%start_date%year))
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
    call read_weather_ts(weather_ts)
    call calc_et0(cell(:)%latitude, cell(:)%altitude, weather_ts)
    print *, 'Weather time series succesfully imported!'

    ! if needed, corrects the kcb values in the crop database to better reflect local climate
    ! call correct_kcb_for_climate() ! todo: implement

    ! builds crop time series (LAI, kcb...) for each cell
    print *, ''
    print *, 'Allocating crop time series...'
    call initialize_crop_ts(crop_ts)
    print *, 'Crop time series succesfully allocated!'
    crop_ts%root_z = 1 ! todo! this is for v2 vs v3 testing! remove afterwards

    ! creates the global variable cn_table
    call import_cn_table() ! todo: eventually read from file, to allow user edits

    ! sets starting conditions for each cell
    print *, ''
    print *, 'Setting initial moisture condition...'
    !call set_initial_crop_status(weather_ts, cell(:)%landuse_id, cell(:)%latitude, crop_ts) !todo
    call set_initial_moisture_condition(soil, cell)
    print *, 'Initial moisture condition succesfully set!'

    ! Reads the decision tables' files
    print *, ''
    print *, 'Importing decision tables...'
    call import_decision_tables(paths%dtbls)
    print *, 'Decision tables succesfully imported!'
end subroutine initialize_sim ! --> goes back to main.f90

! Initializes the soil_stat variable for each cell, according to user options
subroutine set_initial_moisture_condition(soil_stat, cell_info)
    type(soil_status), allocatable, intent(out) :: soil_stat(:)
    type(cell_information), intent(in) :: cell_info(:)
    real(rk), dimension(9) :: theta
    character(len=512) :: path
    character(len=170) :: line
    character(len=16), dimension(10) :: tokens
    integer :: c, i, s_id, ios, cell_n, n_layers, unit, n_tokens
    logical :: first_iteration = .true.

    allocate(soil_stat(options%tot_cells))
    c = 0
    do while (c < options%tot_cells) ! alternative to do c=1, options%tot_cells to allow c=c-1 within loop
        c = c + 1
        soil_stat(c)%h_pond = 0.0
        soil_stat(c)%fw = 1 ! todo: it seems that setting a low value here reduces evaporation throughout the simulation. Investigate!

        if (options%needs_warmup .or. paths%init_condition == '') then ! <-- default condition

            if (first_iteration) then
                print *, 'Setting default values for initial moisture condition.'
                first_iteration = .false.
            end if

            s_id = cell_info(c)%soil_id
            n_layers = soil_db(s_id)%num_layers
            do i = 1, n_layers
                theta(i) = soil_db(s_id)%t_fc(i)
            end do
            cell_n = c

        else                                                        ! <-- custom condition

            if (first_iteration) then
                path = trim(paths%soil_fold)//trim(paths%init_condition)
                print *, 'Importing custom initial condition from file: ', trim(path)
                first_iteration = .false.
                call open_input_file(path, arg%reckless, unit)
            end if

            read(unit, '(A)', iostat=ios) line
            if (ios /= 0) then
                print *, 'Error - reached end of file ', paths%init_condition, ' before reading all cells.'
                print *, '        Verify that the file has the correct number of entries (', itoa(options%tot_cells), ').'
                call pause_and_stop ! todo: another possibility is to fill the remaining cells with default values
            end if

            call split_into_tokens(line, tokens, n_tokens)
            read(tokens(1), *) cell_n
            if (cell_n > options%tot_cells) then
                print *, 'Warning - initial condition file references cell ', itoa(cell_n), ", which is higher than"
                print *, '          the total cell number (', itoa(options%tot_cells), ').'
                c = c - 1
                cycle
            end if

            read(tokens(2:n_tokens), *) theta(1:n_tokens-1)
            theta(n_tokens:9) = no_value

            s_id = cell_info(cell_n)%soil_id
            n_layers = soil_db(s_id)%num_layers
            if (n_layers /= n_tokens-1) then
                print *, 'Warning - in cell', itoa(cell_n), "the number of entries in InitConditionFile (", itoa(n_tokens-1), ")"
                print *, "          doesn't match the layers number in the soil database (", itoa(n_layers), ').'
            end if
        end if

        allocate(soil_stat(cell_n)%lyr(n_layers))
        do i = 1, n_layers
            soil_stat(cell_n)%lyr(i)%h_ = soil_db(s_id)%thickness(i) * theta(i)
        end do
    end do
end subroutine set_initial_moisture_condition

subroutine import_cell_info(cell)
    type(cell_information), allocatable, intent(out) :: cell(:)
    integer :: cell_id, soil_id, district_id, landuse_id, irr_method
    integer :: unit, iostat, i, max_cell_id, n_cells
    real(rk) :: slope, latitude, altitude
    character(len=256) :: line

    open(newunit=unit, file=paths%cell_info, status="old", action="read", iostat=iostat)
    if (iostat /= 0) then
        print *, "Couldn't open file: ", paths%cell_info, " in root folder."
        call pause_and_stop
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

    if (any(options%control_cells > size(cell))) then
        print *, 'Error: control cells IDs cannot be greater than the total number of cells (', size(cell), ').'
        call pause_and_stop
    end if

end subroutine import_cell_info

subroutine pad_data_for_warmup(weather_ts, crop_ts)
    type(weather_time_series), intent(inout) :: weather_ts
    type(crop_time_series), intent(inout) :: crop_ts
    integer :: pad

    pad = options%warmup_days
    print *, 'Padding data for warmup period of', itoa(pad), 'days...'

    call pad2d(weather_ts%temp_max, pad)
    call pad2d(weather_ts%temp_min, pad)
    call pad2d(weather_ts%hum_min, pad)
    call pad2d(weather_ts%hum_max, pad)
    call pad2d(weather_ts%wind, pad)
    call pad2d(weather_ts%h_rain, pad)
    call pad2d(weather_ts%rad, pad)
    call pad2d(weather_ts%et0, pad)

    call pad2d(crop_ts%id, pad)
    call pad2d(crop_ts%root_z, pad)
    call pad2d(crop_ts%lai, pad)
    call pad2d(crop_ts%kcb, pad)
    call pad2d(crop_ts%height, pad)
    call pad2d(crop_ts%cn_pheno, pad)
    ! Add more as needed

    print *, 'Padding complete!'
end subroutine pad_data_for_warmup

! Only called if arg%preview = .true.
subroutine print_parameters
    print *, "Here's the list of all the parameters that will be used in the simulation:"
    print *, "..."
    print *, "Actually, this feature is yet to be implemented!"
end subroutine print_parameters

! Only called if arg%verbose = .true.
subroutine print_initial_condition
    print *, "Here's the initial condition of control cells:"
    print *, "..."
    print *, "Actually, this feature is yet to be implemented!"
end subroutine print_initial_condition

end module mod_initialization