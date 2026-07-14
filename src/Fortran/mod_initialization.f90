module mod_initialization
use mod_cell, only: cell_information
use mod_crop, only: crop_time_series
use mod_databases, only: soil_db, land_db, irr_db
use mod_logger, only: loge, logw, logi
use mod_settings, only: opts, pars, paths, arg
use mod_soil, only: soil_status, initialize_layer_state_from_theta
use mod_utility, only: rk, itoa, itop, pad_2d, pause_and_stop, open_input_file, split_into_tokens, path_to_sibiling_file, &
                    & read_full_line
use mod_technical, only: delimiter
use mod_weather, only: weather_time_series
use mod_water_network, only: node_info, irrigation_unit_info
implicit none
private
public :: import_cell_info, switch_yearly_cell_info, set_initial_moisture_condition, pad_data_for_warmup, &
        & configure_control_cell_simulation

contains

subroutine configure_control_cell_simulation(irrigation_units)
    type(irrigation_unit_info), intent(inout) :: irrigation_units(:)
    logical, allocatable :: selected(:)
    integer, allocatable :: filtered_ids(:)
    integer :: i

    if (.not. opts%simulate_control_cells_only) return

    if (size(opts%control_cells) == 0) then
        call loge('simulate_control_cells_only requires at least one control cell.')
        call pause_and_stop
    end if
    if (any(opts%control_cells < 1) .or. any(opts%control_cells > opts%tot_cells)) then
        call loge('Control-cell-only simulation contains an invalid cell ID.')
        call pause_and_stop
    end if
    do i = 1, size(opts%control_cells)
        if (count(opts%control_cells == opts%control_cells(i)) > 1) then
            call loge('Control-cell-only simulation contains duplicate cell IDs.')
            call pause_and_stop
        end if
    end do

    allocate(selected(opts%tot_cells)); selected = .false.
    selected(opts%control_cells) = .true.
    do i = 1, size(irrigation_units)
        filtered_ids = pack(irrigation_units(i)%cell_ids, selected(irrigation_units(i)%cell_ids))
        call move_alloc(filtered_ids, irrigation_units(i)%cell_ids)
    end do

    opts%print_spatial_et0 = .false.
    opts%print_spatial_irrigation = .false.
    opts%print_spatial_transpiration_actual = .false.
    opts%print_spatial_transpiration_potential = .false.
    opts%print_spatial_evaporation = .false.

    call logw('Standalone control-cell-only mode: only control cells will be solved; spatial outputs are disabled.')
    if (opts%use_water_availability) then
        call logw('Water-network results in control-cell-only mode exclude demand and reuse from other cells.')
    end if
end subroutine configure_control_cell_simulation

subroutine import_cell_info(cells, default_wtable_z)
    type(cell_information), allocatable, intent(out) :: cells(:)
    real(rk), intent(in) :: default_wtable_z
    integer :: cell_id, soil_id, iu_id, landuse_id, irr_method
    integer :: unit, iostat, max_cell_id, n_cells
    real(rk) :: slope, latitude, altitude, area_m2
    character(len=256) :: line

    open(newunit=unit, file=paths%cell_info, status="old", action="read", iostat=iostat)
    if (iostat /= 0) then
        call loge("Couldn't open file: "//paths%cell_info//" in root folder.")
        call pause_and_stop
    end if
    max_cell_id = 0
    n_cells = 0

    read(unit, '(A)', iostat=iostat) line
    do
        read(unit, *, iostat=iostat) cell_id, soil_id, landuse_id, iu_id, irr_method, slope, latitude, altitude, area_m2
        if (iostat /= 0) exit
        if (cell_id > max_cell_id) max_cell_id = cell_id
        n_cells = n_cells + 1
    end do
    allocate(cells(max_cell_id))

    cells(:)%soil_id = 0
    cells(:)%landuse_id = 0
    cells(:)%iu_id = 0
    cells(:)%irr_method = 0
    cells(:)%slope = 0.0
    cells(:)%latitude = 0.0
    cells(:)%altitude = 0.0
    cells(:)%area_m2 = 0.0
    cells(:)%wtable_z = default_wtable_z
    cells(:)%appl_eff = 1.0_rk

    rewind(unit)
    read(unit, '(A)', iostat=iostat) line
    do
        read(unit, *, iostat=iostat) cell_id, soil_id, landuse_id, iu_id, irr_method, slope, latitude, altitude, area_m2
        if (iostat /= 0) exit
        cells(cell_id)%soil_id = soil_id
        cells(cell_id)%iu_id = iu_id
        cells(cell_id)%landuse_id = landuse_id
        cells(cell_id)%slope = slope
        cells(cell_id)%latitude = latitude
        cells(cell_id)%altitude = altitude
        cells(cell_id)%irr_method = merge(irr_method, 0, opts%sim_mode /= 0)
        cells(cell_id)%area_m2 = area_m2
        cells(cell_id)%wtable_z = default_wtable_z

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

    ! Deals with information that might change over the simulation years: landuse and irrigation method
    call initialize_yearly_cell_info(cells)
    call import_yearly_cell_info(cells, path_to_sibiling_file(paths%cell_info, 'cell_landuse_by_year.txt'), 'landuse')
    if (opts%sim_mode /= 0) then
        call import_yearly_cell_info(cells, path_to_sibiling_file(paths%cell_info, 'cell_irr_method_by_year.txt'), 'irrigation')
        call import_yearly_appl_eff(cells, irrigation_folder_file('appl_eff_by_year.txt'))
    end if
    call switch_yearly_cell_info(cells, opts%start_date%year)

    if (any(opts%control_cells > size(cells))) then
        call loge('Control cells IDs cannot be greater than the total number of cells ('//itoa(size(cells))//').')
        call pause_and_stop
    end if
end subroutine import_cell_info

subroutine initialize_yearly_cell_info(cells)
    type(cell_information), intent(inout) :: cells(:)
    integer :: c, y0, y1

    y0 = opts%start_date%year
    y1 = opts%end_date%year

    do c = 1, size(cells)
        if (allocated(cells(c)%landuse_by_year)) deallocate(cells(c)%landuse_by_year)
        if (allocated(cells(c)%irr_method_by_year)) deallocate(cells(c)%irr_method_by_year)
        if (allocated(cells(c)%appl_eff_by_year)) deallocate(cells(c)%appl_eff_by_year)

        allocate(cells(c)%landuse_by_year(y0:y1))
        allocate(cells(c)%irr_method_by_year(y0:y1))
        allocate(cells(c)%appl_eff_by_year(y0:y1))

        cells(c)%landuse_by_year(:) = cells(c)%landuse_id
        cells(c)%irr_method_by_year(:) = cells(c)%irr_method
        cells(c)%appl_eff_by_year(:) = cells(c)%appl_eff
    end do
end subroutine initialize_yearly_cell_info

subroutine switch_yearly_cell_info(cells, year)
    type(cell_information), intent(inout) :: cells(:)
    integer, intent(in) :: year
    integer :: c

    if (size(cells) == 0) return
    if (.not. allocated(cells(1)%landuse_by_year)) return
    if (year < lbound(cells(1)%landuse_by_year, 1) .or. year > ubound(cells(1)%landuse_by_year, 1)) return

    do c = 1, size(cells)
        cells(c)%landuse_id = cells(c)%landuse_by_year(year)
        cells(c)%irr_method = cells(c)%irr_method_by_year(year)
        cells(c)%appl_eff = cells(c)%appl_eff_by_year(year)
    end do
end subroutine switch_yearly_cell_info

subroutine import_yearly_cell_info(cells, filepath, schedule_kind)
    type(cell_information), intent(inout) :: cells(:)
    character(len=*), intent(in) :: filepath, schedule_kind

    integer :: unit, ios, year, cell_id, id
    integer, allocatable :: ids(:)
    logical :: exists

    inquire(file=filepath, exist=exists)
    if (.not. exists) return

    call logi('Importing yearly cell '//trim(schedule_kind)//' overrides from '//trim(filepath))
    call open_input_file(filepath, arg%reckless, unit)
    call validate_yearly_cell_info_columns(unit, filepath, size(cells))
    allocate(ids(size(cells)))

    do
        read(unit, *, iostat=ios) year, ids
        if (ios < 0) exit
        if (ios > 0) then
            call loge('Invalid row format in '//trim(filepath)//&
                    &'. Expected one year followed by one value for each simulation cell.')
            call pause_and_stop
        end if
        if (year < opts%start_date%year .or. year > opts%end_date%year) cycle

        do cell_id = 1, size(cells)
            id = ids(cell_id)

            select case (schedule_kind)
                case('landuse')
                    if (all(land_db(:)%id /= id)) then
                        call loge('Yearly landuse override references ID '//itop(id)//&
                                &', which is not present in the landuse database.',cell=cell_id)
                        call pause_and_stop
                    end if
                    cells(cell_id)%landuse_by_year(year) = id
                case('irrigation')
                    if (all(irr_db(:)%id /= id)) then
                        call loge('Yearly irrigation override references method ID '//itop(id)//&
                                &', which is not present in the irrigation database.', cell=cell_id)
                        call pause_and_stop
                    end if
                    cells(cell_id)%irr_method_by_year(year) = id
            end select
        end do
    end do

    close(unit)
end subroutine import_yearly_cell_info

subroutine import_yearly_appl_eff(cells, filepath)
    type(cell_information), intent(inout) :: cells(:)
    character(len=*), intent(in) :: filepath

    integer :: unit, ios, year, cell_id
    real(rk), allocatable :: values(:)
    logical :: exists

    inquire(file=filepath, exist=exists)
    if (.not. exists) return

    call logi('Importing yearly cell application-efficiency overrides from '//trim(filepath))
    call open_input_file(filepath, arg%reckless, unit)
    call validate_yearly_cell_info_columns(unit, filepath, size(cells))
    allocate(values(size(cells)))

    do
        read(unit, *, iostat=ios) year, values
        if (ios < 0) exit
        if (ios > 0) then
            call loge('Invalid row format in '//trim(filepath)//&
                    &'. Expected one year followed by one value for each simulation cell.')
            call pause_and_stop
        end if
        if (year < opts%start_date%year .or. year > opts%end_date%year) cycle

        do cell_id = 1, size(cells)
            if (values(cell_id) <= 0._rk .or. values(cell_id) > 1._rk) then
                call loge('Yearly application efficiency must be > 0 and <= 1 in '//trim(filepath)//'.', cell=cell_id)
                call pause_and_stop
            end if
            cells(cell_id)%appl_eff_by_year(year) = values(cell_id)
        end do
    end do

    close(unit)
end subroutine import_yearly_appl_eff

subroutine validate_yearly_cell_info_columns(unit, filepath, n_cells)
    integer, intent(in) :: unit, n_cells
    character(len=*), intent(in) :: filepath

    character(len=:), allocatable :: line
    character(len=32), allocatable :: tokens(:)
    integer :: ios, nfields

    call read_full_line(unit, line, ios)
    if (ios /= 0) then
        call loge('Could not read the first data row in '//trim(filepath)//'.')
        call pause_and_stop
    end if

    allocate(tokens(max(n_cells + 2, 32)))
    tokens = ''
    call split_into_tokens(line, tokens, nfields)
    if (nfields /= n_cells + 1) then
        call loge('Invalid row format in '//trim(filepath)//'. Expected one year followed by one value for each simulation cell.')
        call pause_and_stop
    end if

    backspace(unit)
end subroutine validate_yearly_cell_info_columns

function irrigation_folder_file(filename) result(filepath)
    character(len=*), intent(in) :: filename
    character(len=512) :: filepath

    character(len=512) :: folder
    integer :: last_char, split

    folder = trim(paths%irr_methods_fold)
    last_char = len_trim(folder)
    do while (last_char > 0 .and. index(trim(delimiter), folder(last_char:last_char)) > 0)
        last_char = last_char - 1
    end do

    split = scan(folder(:last_char), delimiter, back=.true.)
    if (split > 0) then
        filepath = folder(:split)//trim(filename)
    else
        filepath = trim(paths%irr_methods_fold)//trim(filename)
    end if
end function irrigation_folder_file

! Initializes the soil_stat variable for each cell, according to user options
subroutine set_initial_moisture_condition(soil_stat, cells)
    type(soil_status), allocatable, intent(out) :: soil_stat(:)
    type(cell_information), intent(in) :: cells(:)
    real(rk), dimension(99) :: theta, h_store, psi
    character(len=512) :: path
    character(len=170) :: line
    character(len=16), dimension(10) :: tokens
    integer :: c, i, s_id, ios, cell_n, n_layers, unit, n_tokens, n_theta
    logical :: first_iteration

    first_iteration = .true.
    allocate(soil_stat(opts%tot_cells))
    c = 0
    do while (c < opts%tot_cells)
        c = c + 1

        if (opts%needs_warmup .or. trim(paths%init_condition) == '') then
            if (first_iteration) then
                call logi('Setting all layers to field capacity...')
                first_iteration = .false.
            end if

            s_id = cells(c)%soil_id
            n_layers = soil_db(s_id)%num_layers
            do i = 1, n_layers
                theta(i) = soil_db(s_id)%t_fc(i)
            end do
            cell_n = c
        else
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
                call pause_and_stop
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

            s_id = cells(cell_n)%soil_id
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

subroutine pad_data_for_warmup(weather_ts, crop_ts, wtable_ts, water_nodes, irrigation_units)
    type(weather_time_series), intent(inout) :: weather_ts
    type(crop_time_series), intent(inout) :: crop_ts
    real(rk), allocatable, intent(inout) :: wtable_ts(:,:)
    type(node_info), allocatable, intent(inout), optional :: water_nodes(:)
    type(irrigation_unit_info), allocatable, intent(inout), optional :: irrigation_units(:)
    integer :: pad

    pad = opts%warmup_days
    call logi('Padding data for warmup period of'//itop(pad)//'days...')

    call pad_2d(weather_ts%temp_max, pad)
    call pad_2d(weather_ts%temp_min, pad)
    call pad_2d(weather_ts%hum_min,  pad)
    call pad_2d(weather_ts%hum_max,  pad)
    call pad_2d(weather_ts%wind,     pad)
    call pad_2d(weather_ts%h_rain,   pad)
    call pad_2d(weather_ts%rad,      pad)
    call pad_2d(weather_ts%et0,      pad)

    call pad_2d(crop_ts%id,         pad)
    call pad_2d(crop_ts%root_z,     pad)
    call pad_2d(crop_ts%lai,        pad)
    call pad_2d(crop_ts%kc_b,       pad)
    call pad_2d(crop_ts%height,     pad)
    call pad_2d(crop_ts%cn_pheno,   pad)
    call pad_2d(crop_ts%gdd,        pad)
    call pad_2d(crop_ts%is_growing, pad)
    call pad_2d(crop_ts%vern_days,  pad)

    if (opts%wtable_is_measured) then
        call pad_2d(wtable_ts, pad)
    end if

    if (present(water_nodes)) call pad_measured_source_flows(water_nodes, pad)
    if (present(irrigation_units)) call pad_irrigation_unit_turns(irrigation_units, pad)

    call logi('Padding complete!')
end subroutine pad_data_for_warmup

subroutine pad_measured_source_flows(water_nodes, pad)
    type(node_info), allocatable, intent(inout) :: water_nodes(:)
    integer, intent(in) :: pad

    real(rk), allocatable :: flow_ts(:,:)
    integer :: node_idx

    if (.not. allocated(water_nodes)) return

    do node_idx = 1, size(water_nodes)
        if (.not. allocated(water_nodes(node_idx)%discharge)) cycle

        allocate(flow_ts(1, size(water_nodes(node_idx)%discharge)))
        flow_ts(1, :) = water_nodes(node_idx)%discharge
        call pad_2d(flow_ts, pad)
        water_nodes(node_idx)%discharge = flow_ts(1, :)
        deallocate(flow_ts)
    end do
end subroutine pad_measured_source_flows

subroutine pad_irrigation_unit_turns(irrigation_units, pad)
    type(irrigation_unit_info), allocatable, intent(inout) :: irrigation_units(:)
    integer, intent(in) :: pad

    logical, allocatable :: turn_ts(:,:)
    integer :: iu_idx

    if (.not. allocated(irrigation_units)) return
    if (.not. opts%use_irrigation_turns) return

    do iu_idx = 1, size(irrigation_units)
        if (.not. allocated(irrigation_units(iu_idx)%turn_active)) cycle

        allocate(turn_ts(1, size(irrigation_units(iu_idx)%turn_active)))
        turn_ts(1, :) = irrigation_units(iu_idx)%turn_active
        call pad_2d(turn_ts, pad)
        irrigation_units(iu_idx)%turn_active = turn_ts(1, :)
        deallocate(turn_ts)
    end do
end subroutine pad_irrigation_unit_turns

end module mod_initialization
