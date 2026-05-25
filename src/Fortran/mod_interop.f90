module mod_interop
use mod_spacetime, only: get_sim_length, date, fill_date, is_leap, get_date_string, update_doy
use mod_utility, only: rk, itoa, itop, pad_2d, pause_and_stop, import_time_series, &
                     & open_input_file, split_into_tokens, clean_whitespace, array_to_string, no_value
use mod_technical, only: get_os_information, c_to_f_string
use mod_runoff, only: load_cn_table
use mod_databases, only: import_databases, soil_db, land_db, irr_db
use mod_crop, only: crop_time_series, initialize_crop_ts, set_starting_crops
use mod_weather, only: weather_time_series, read_weather_ts, calc_et0
use mod_settings, only: opts, pars, paths, read_user_options, arg, look_for_command_arguments, print_arguments_help
use mod_decision_tables, only: import_decision_tables
use mod_soil, only: soil_status, initialize_layer_state_from_theta
use mod_cell, only: cell_information
use mod_logger, only: loge, logw, logi
use iso_c_binding
use mod_output, only: prepare_output_files, print_final_condition, close_output_files
use mod_loop, only: run_one_cell, pass_outputs
use mod_solve_balance, only: reset_timestep_usage_counters, print_timestep_usage_summary, &
                           & print_nonconvergence_diagnostics
implicit none
private
public :: initialize_sim, get_sim_info, start_loop, run_one_day, get_results, finalize_sim

type(weather_time_series) :: w_ts
type(crop_time_series) :: c_ts
type(soil_status), allocatable :: soil(:)
type(cell_information), allocatable :: cell(:)
real(rk), allocatable :: wtab_ts(:,:)
real(rk), allocatable :: h_irr_day(:)
logical :: warming_up
real(rk), parameter :: default_wtable_z = 9999._rk ! [m] effectively absent water table, but still safe to convert to mm

contains

subroutine initialize_sim(sim_path_c) bind(c, name = "initialize_sim")
    character(kind=c_char), intent(in) :: sim_path_c(*) ! C string (null-terminated)

    character(len=:), allocatable :: sim_path
    integer :: i0
    character(len=64) :: options_file

    print *, ''
    print*, "======================================================================="
    print*, "                      Initializing simulation...                       "
    print*, "======================================================================="
    print *, ''

    ! Convert C string to Fortran string
    i0 = 1
    do while (sim_path_c(i0) /= c_null_char)
        i0 = i0 + 1
    end do
    sim_path = c_to_f_string(sim_path_c(1:i0-1))

    ! Create global variables "delimiter" ("\\" or "/") and "os" (e.g. "Windows").
    call get_os_information()

    ! Looks for command line arguments and stores them in global variable 'arg'
    call look_for_command_arguments()
    if (arg%help) call print_arguments_help

    if (arg%custom_filename) then
        options_file = arg%options_file
    else
        options_file = 'idragra_parameters.txt'
    end if

    ! reads simulation options as well as user-defined parameters
    call logi('Reading '//trim(options_file)//'...')
    call read_user_options(sim_path, options_file)
    opts%sim_length = get_sim_length(opts%start_date, opts%end_date)
    opts%warmup_days = merge(opts%warmup_years*366, opts%warmup_years*365, is_leap(opts%start_date%year)) ! todo: what if start_date is after Feb 28?
    call logi(trim(options_file)//' successfully imported!')
    call logi('Simulation length:'//itop(opts%sim_length)//'days.')
    call logi('Warmup period:'//itop(opts%warmup_days)//'days.')
    call logi('control cells: '//array_to_string(opts%control_cells, ",")//' (certain outputs are only printed for these cells)')

    ! creates the global variables soil_db, crop_db and irr_db
    print *, ''
    call logi('Reading databases...')
    call import_databases()
    call logi('Finished reading databases!')

    ! imports information about each cell (soil_id, coordinates, landuse, etc.)
    print *, ''
    call logi('Importing cell information...')
    call import_cell_info()
    opts%tot_cells = size(cell)
    call logi('Found information about'//itop(opts%tot_cells)//'simulation cells.')

    ! reads weather data from input files and calculates weather_ts%et0
    print *, ''
    call logi('Importing weather time series...')
    call read_weather_ts(w_ts)
    call calc_et0(cell(:)%latitude, cell(:)%altitude, w_ts)
    call logi('Weather time series successfully imported!')

    ! if needed, corrects the kcb values in the crop database to better reflect local climate
    ! call correct_kcb_for_climate() ! todo: implement

    ! builds crop time series (LAI, kcb...) for each cell
    print *, ''
    call logi('Allocating crop time series...')
    call initialize_crop_ts(c_ts)
    call logi('Crop time series successfully allocated!')

    ! fills the cn_table variable (local to mod_runoff)
    call load_cn_table() ! todo: eventually read from file, to allow user edits

    ! imports water table measured data
    if (opts%wtable_is_measured) then
        print *, ''
        call logi('Importing water table time series...')
        allocate(wtab_ts(opts%tot_cells, opts%sim_length))
        wtab_ts(:,:) = import_time_series(opts%sim_length, opts%tot_cells, paths%wtab_fold, paths%wtable, arg%reckless)
        call logi('Water table time series successfully imported!')
    end if

    ! sets starting conditions for each cell
    print *, ''
    call logi('Setting initial moisture condition...')
    call set_initial_moisture_condition(soil, cell)
    call logi('Initial moisture condition successfully set!')

    ! Reads the decision tables' files
    print *, ''
    call logi('Importing decision tables...')
    call import_decision_tables(paths%dtbls)
    call logi('Decision tables successfully imported!')

    ! Pads data for warmup period if needed
    if (opts%needs_warmup) call pad_data_for_warmup(w_ts, c_ts, wtab_ts)

    ! Runs a barebones version of update_crop_status to have a reasonable crop status on the first day of simulation
    call set_starting_crops(cell, w_ts%temp_max, w_ts%temp_min, c_ts)

    ! Opens all output files needed for this simulation
    call prepare_output_files(cell)

    print *, ''
    call logi("Simulation initialization complete!")
end subroutine initialize_sim

subroutine get_sim_info(sim_length, warmup_days, tot_cells, needs_modflow_sim, p_control_cells, max_control_cells, &
                       & control_cell_count) bind(c, name = "get_sim_info")
    integer(c_int), intent(out) :: sim_length, warmup_days, tot_cells, control_cell_count
    logical(c_bool), intent(out) :: needs_modflow_sim
    type(c_ptr), value :: p_control_cells
    integer(c_int), value :: max_control_cells

    integer(c_int), pointer :: control_cells(:) => null()
    integer :: n_copy

    sim_length = opts%sim_length
    warmup_days = opts%warmup_days
    tot_cells = opts%tot_cells
    needs_modflow_sim = opts%needs_modflow_sim

    if (allocated(opts%control_cells) .and. size(opts%control_cells) > 0) then
        control_cell_count = size(opts%control_cells)
    else
        control_cell_count = 0
    end if

    if (c_associated(p_control_cells) .and. max_control_cells > 0 .and. control_cell_count > 0) then
        call c_f_pointer(p_control_cells, control_cells, [max_control_cells])
        n_copy = min(control_cell_count, max_control_cells)
        control_cells(1:n_copy) = opts%control_cells(1:n_copy)
    end if
end subroutine get_sim_info

! Initializes the soil_stat variable for each cell, according to user options
subroutine set_initial_moisture_condition(soil_stat, cell_info)
    type(soil_status), allocatable, intent(out) :: soil_stat(:)
    type(cell_information), intent(in) :: cell_info(:)
    real(rk), dimension(9) :: theta, h_store, psi
    character(len=512) :: path
    character(len=170) :: line
    character(len=16), dimension(10) :: tokens
    integer :: c, i, s_id, ios, cell_n, n_layers, unit, n_tokens, n_theta
    logical :: first_iteration

    first_iteration = .true.
    allocate(soil_stat(opts%tot_cells))
    c = 0
    do while (c < opts%tot_cells) ! alternative to do c=1, options%tot_cells to allow c=c-1 within loop
        c = c + 1

        if (opts%needs_warmup .or. trim(paths%init_condition) == '') then ! <-- default condition

            if (first_iteration) then
                call logi('Setting all layers to field capacity...')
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
                call logi('Importing custom initial condition from file: '//trim(path))
                first_iteration = .false.
                call open_input_file(path, arg%reckless, unit)
            end if

            read(unit, '(A)', iostat=ios) line
            if (ios /= 0) then
                call loge('Reached end of file '//trim(path)//' before reading all cells. &
                         &Verify that the file has the correct number of entries ('//itoa(opts%tot_cells)//').')
                call pause_and_stop ! todo: another possibility is to fill the remaining cells with default values
            end if

            call split_into_tokens(line, tokens, n_tokens)
            read(tokens(1), *, iostat=ios) cell_n
            if (ios /= 0) then
                call loge('Could not read the cell id in InitConditionFile line: '//trim(line))
                call pause_and_stop
            end if
            if (cell_n > opts%tot_cells) then
                call logw("initial condition file references cell "//itop(cell_n)//", which is higher than &
                         &the total cell number ("//itop(opts%tot_cells)//").")
                c = c - 1
                cycle
            end if

            s_id = cell_info(cell_n)%soil_id
            n_layers = soil_db(s_id)%num_layers
            theta(1:n_layers) = soil_db(s_id)%t_fc(1:n_layers)
            n_theta = min(n_tokens - 1, n_layers)
            if (n_theta > 0) read(tokens(2:n_theta+1), *) theta(1:n_theta)
            if (n_layers /= n_tokens-1) then
                call logw('In cell'//itop(cell_n)//"the number of entries in InitConditionFile ("//itop(n_tokens-1)//&
                         &") doesn't match the layers number in the soil database ("//itop(n_layers)//').')
                if (n_tokens - 1 < n_layers) then
                    call logw('Missing initial moisture values in cell'//itop(cell_n)//'were set to field capacity.')
                end if
            end if
        end if

        allocate(soil_stat(cell_n)%lyr(n_layers))
        call initialize_layer_state_from_theta(s_id, theta(1:n_layers), soil_db(s_id)%thickness(1:n_layers), &
                                             & h_store(1:n_layers), psi(1:n_layers))
        do i = 1, n_layers
            soil_stat(cell_n)%lyr(i)%h = h_store(i)
            soil_stat(cell_n)%lyr(i)%psi = psi(i)
        end do
    end do
end subroutine set_initial_moisture_condition

subroutine import_cell_info
    integer :: cell_id, soil_id, district_id, landuse_id, irr_method
    integer :: unit, iostat, i, max_cell_id, n_cells
    real(rk) :: slope, latitude, altitude
    character(len=256) :: line

    open(newunit=unit, file=paths%cell_info, status="old", action="read", iostat=iostat)
    if (iostat /= 0) then
        call loge("Couldn't open file: "//paths%cell_info//" in root folder.")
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
        cell(cell_id)%irr_method = merge(irr_method, 0, opts%sim_mode /= 0) ! todo: is this a good safeguard against "Fortran runtime error: Index '1' of dimension 1 of array 'irr_db' above upper bound of 0", or will this create headaches in the future?
        cell(cell_id)%area_m2 = pars%cell_size_m2 ! All cells have the same area for now (set in idragra_parameters.txt)

        ! Verifies whether the referenced soil, landuse and irrigation method exist in their respective databases
        if (arg%verbose) then
            if (all(soil_db(:)%id /= soil_id)) then
                call loge('Invalid reference to soil with ID '//itop(soil_id)//&
                        &', which is not present in the soil database.', cell=cell_id)
                call pause_and_stop
            end if
            if (all(land_db(:)%id /= landuse_id)) then
                call loge('Invalid reference to landuse with ID '//itop(landuse_id)//&
                        &', which is not present in the landuse database.', cell=cell_id)
                call pause_and_stop
            end if
            if (opts%sim_mode /= 0) then
                if (all(irr_db(:)%id /= irr_method)) then
                    call loge('Invalid reference to irrigation method with ID '//itop(irr_method)//&
                            &', which is not present in the irrigation database.', cell=cell_id)
                    call pause_and_stop
                end if
            end if
        end if

    end do
    close(unit)

    if (any(opts%control_cells > size(cell))) then
        call loge('Control cells IDs cannot be greater than the total number of cells ('//itoa(size(cell))//').')
        call pause_and_stop
    end if

end subroutine import_cell_info

subroutine pad_data_for_warmup(weather_ts, crop_ts, wtable_ts)
    type(weather_time_series), intent(inout) :: weather_ts
    type(crop_time_series), intent(inout) :: crop_ts
    real(rk), allocatable, intent(inout) :: wtable_ts(:,:)
    integer :: pad

    pad = opts%warmup_days
    call logi('Padding data for warmup period of'//itop(pad)//'days...')

    ! Prepends "pad" days to weather time series arrays, taking the values from the first "pad" days
    call pad_2d(weather_ts%temp_max, pad)
    call pad_2d(weather_ts%temp_min, pad)
    call pad_2d(weather_ts%hum_min,  pad)
    call pad_2d(weather_ts%hum_max,  pad)
    call pad_2d(weather_ts%wind,     pad)
    call pad_2d(weather_ts%h_rain,   pad)
    call pad_2d(weather_ts%rad,      pad)
    call pad_2d(weather_ts%et0,      pad)

    ! Pads crop time series arrays (not yet initialized - this just increases their size)
    call pad_2d(crop_ts%id,         pad)
    call pad_2d(crop_ts%root_z,     pad)
    call pad_2d(crop_ts%lai,        pad)
    call pad_2d(crop_ts%kc_b,       pad)
    call pad_2d(crop_ts%height,     pad)
    call pad_2d(crop_ts%cn_pheno,   pad)
    call pad_2d(crop_ts%gdd,        pad)
    call pad_2d(crop_ts%is_growing, pad)
    call pad_2d(crop_ts%vern_days,  pad)

    ! Pads the water table measured data (if present)
    if (opts%wtable_is_measured) then
        call pad_2d(wtable_ts, pad)
    end if

    call logi('Padding complete!')
end subroutine pad_data_for_warmup

subroutine start_loop(doy, year) bind(c, name = "start_loop")
    integer(c_int), intent(out) :: doy, year

    if (opts%needs_warmup) then
        warming_up = .true.
        print *, "-----------------------------------------------------------------------"
        print *, "                       Running warmup period...                        "
        print *, "-----------------------------------------------------------------------"
    else
        warming_up = .false.
    end if
    call reset_timestep_usage_counters()

    if (allocated(h_irr_day)) deallocate(h_irr_day)
    allocate(h_irr_day(opts%tot_cells))

    doy = opts%start_date%doy
    year = opts%start_date%year
end subroutine start_loop

subroutine run_one_day(doy, year, tot_cells, wtable_modflow) bind(c, name = "run_one_day")
    integer(c_int), intent(inout) :: doy, year
    integer(c_int), value :: tot_cells ! Passed because wtable_modflow must have an explicit size (standard c interop)
    real(rk), intent(in) :: wtable_modflow(tot_cells)

    integer :: warmup_year = 0, d = 1, c
    character(len=10) :: current_date

    if (opts%needs_modflow_sim) then
        cell(:)%wtable_z = wtable_modflow(:)
    else if (opts%wtable_is_measured) then
        cell(:)%wtable_z = wtab_ts(:, d)
    else
        cell(:)%wtable_z = default_wtable_z
    end if

    if (warming_up .and. d > opts%warmup_days) then
        warming_up = .false.
        print *, ""
        print *, "-----------------------------------------------------------------------"
        print *, "            Warmup period ended. Starting simulation loop.             "
        print *, "             From now on, output files will be generated.              "
        print *, "-----------------------------------------------------------------------"
        doy = opts%start_date%doy
        year = opts%start_date%year
        call reset_timestep_usage_counters()
    end if

    if (doy == 1) then
        print *, "" ! blank line for clarity
        if (warming_up) then
            warmup_year = warmup_year + 1
            call logi("Simulating warmup year"//itop(year)//"["//itoa(warmup_year)//"/"//itoa(opts%warmup_years)//"]...")
        else
            call logi("Simulating year "//itoa(year)//"...")
        end if
    end if
    if (arg%verbose) call logi("Simulating day "//itoa(doy)//"...")

    current_date = get_date_string(year, doy)

    cell_by_cell: do c = 1, opts%tot_cells
        call run_one_cell(c, d, doy, current_date, w_ts, c_ts, soil, cell, h_irr_day)
    end do cell_by_cell

    if (.not. warming_up .or. opts%print_warmup) call pass_outputs(d, current_date, w_ts, c_ts, soil, cell, h_irr_day)

    d = d + 1
    call update_doy(doy, year, warming_up)
end subroutine run_one_day

subroutine get_results(tot_cells, p_mask, p_h_irr, p_h_perc, p_h_t, p_h_e) bind(C, name="get_results")
    integer(c_int), value :: tot_cells
    type(c_ptr), value :: p_mask
    type(c_ptr), value :: p_h_irr, p_h_perc, p_h_t, p_h_e

    integer(c_int), pointer :: mask(:) => null()
    real(c_double), pointer :: h_irr(:) => null(), h_perc(:) => null(), h_t(:) => null(), h_e(:) => null()

    integer :: c, last_lyr, l
    logical :: return_c

    if (c_associated(p_mask))    call c_f_pointer(p_mask,  mask,   [tot_cells])
    if (c_associated(p_h_irr))   call c_f_pointer(p_h_irr, h_irr,  [tot_cells])
    if (c_associated(p_h_perc))  call c_f_pointer(p_h_perc,h_perc, [tot_cells])
    if (c_associated(p_h_t))     call c_f_pointer(p_h_t,   h_t,    [tot_cells])
    if (c_associated(p_h_e))     call c_f_pointer(p_h_e,   h_e,    [tot_cells])

    if (associated(h_irr))  h_irr  = no_value
    if (associated(h_perc)) h_perc = no_value
    if (associated(h_t))    h_t    = no_value
    if (associated(h_e))    h_e    = no_value

    do c = 1, tot_cells
        return_c = .true.
        last_lyr = size(soil(c)%lyr(:), dim=1) ! todo: if water table is simulated, this should be adjusted to the last non-fully-submerged layer
        if (associated(mask)) return_c = (mask(c) /= 0_c_int)

        if (return_c) then
            if (associated(h_irr))  h_irr(c)  = h_irr_day(c)
            if (associated(h_perc)) h_perc(c) = sum(soil(c)%lyr(last_lyr)%h_perc_24(:))
            if (associated(h_t))    h_t(c)    = sum([ ( sum(soil(c)%lyr(l)%h_t_24), l=1, size(soil(c)%lyr) ) ])
            if (associated(h_e))    h_e(c)    = sum(soil(c)%h_e_24)
        end if
    end do
end subroutine get_results

subroutine finalize_sim() bind(c, name = "finalize_sim")
    print *, ""
    call print_timestep_usage_summary()
    call print_nonconvergence_diagnostics()
    call close_output_files()
    call print_final_condition(soil)
    print *, ""
end subroutine finalize_sim

end module mod_interop
