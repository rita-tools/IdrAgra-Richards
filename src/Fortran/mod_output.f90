module mod_output
use, intrinsic :: iso_fortran_env, only: output_unit
use mod_soil, only: soil_status
use mod_cell, only: cell_information
use mod_settings, only: opts, pars, paths, arg, is_control_cell
use mod_weather, only: weather_time_series
use mod_databases, only: soil_db, land_db, irr_db, crop_db
use mod_technical, only: os, get_os_information, delimiter
use mod_utility, only: rk, itop, ftop, check_optional_flag, itoa, ftoa, btoa, no_value_i, &
                     & lower_case, pause_and_stop
use mod_crop, only: crop_time_series
use mod_water_network, only: link_info
use mod_spacetime, only: date_type, parse_date, add_days
use mod_logger, only: loge, logw, logi
implicit none
private
public :: print_final_condition, print_solver_trace, print_substep_bottom_diagnostics, &
        & print_hourly_storage_diagnostics, prepare_output_files,                      &
        & write_control_cells_outputs, write_spatial_outputs,                          &
        & write_network_link_flows, write_nonconvergence_diagnostics, close_output_files

#ifndef IDRAGRA_VERSION
#define IDRAGRA_VERSION "unknown"
#endif

#ifndef IDRAGRA_BUILD_DATE
#define IDRAGRA_BUILD_DATE "unknown"
#endif

character(len=*), parameter :: VERSION = IDRAGRA_VERSION

type output_file
    integer :: unit = 0
    character(len=150) :: path
    character(len=64) :: name
    logical :: is_debug = .false.                  ! if .true., the file is only generated in verbose mode
    logical :: is_essential = .false.              ! if .true., the file is generated even in succint mode
    logical :: is_enabled                          ! Whether or not the file will be generated.
                                                  ! Depends on the flags above.
    character(len=32), allocatable :: col_names(:) ! Names of the columns used to print headers.
end type output_file
type(output_file), allocatable :: files(:) ! accessible throughout the module

integer, allocatable :: balance_unit_by_cell(:), pheno_unit_by_cell(:)
integer, allocatable :: network_flow_unit_by_link(:)

character(len=*), parameter :: control_output_folder = 'control_cells'

real(rk), allocatable :: spatial_irr(:), spatial_t_act(:), spatial_t_pot(:), spatial_evap(:), spatial_et0(:)
integer :: spatial_et0_unit = 0, spatial_irr_unit = 0, spatial_t_act_unit = 0, spatial_t_pot_unit = 0
integer :: spatial_evap_unit = 0
integer :: spatial_start_dos = 0
character(len=10) :: spatial_start_date = ''

interface set_row_field
    module procedure set_row_field_int, set_row_field_real, set_row_field_string, set_row_field_logical
end interface

contains

subroutine append_output_field(line, field)
    character(len=:), allocatable, intent(inout) :: line
    character(len=*), intent(in) :: field

    if (.not. allocated(line)) then
        line = trim(field)
    else
        line = trim(line) // opts%separator // trim(field)
    end if
end subroutine append_output_field

function int_output_field(value) result(field)
    integer, intent(in) :: value
    character(len=:), allocatable :: field
    character(len=32) :: buffer

    write(buffer, '(I0)') value
    field = trim(buffer)
end function int_output_field

function int8_output_field(value) result(field)
    integer(kind=8), intent(in) :: value
    character(len=:), allocatable :: field
    character(len=32) :: buffer

    write(buffer, '(I0)') value
    field = trim(buffer)
end function int8_output_field

function real_output_field(value, fmt) result(field)
    real(rk), intent(in) :: value
    character(len=*), intent(in) :: fmt
    character(len=:), allocatable :: field
    character(len=64) :: buffer

    write(buffer, fmt) value
    field = adjustl(trim(buffer))
end function real_output_field

function text_output_field(value) result(field)
    character(len=*), intent(in) :: value
    character(len=:), allocatable :: field

    field = trim(value)
end function text_output_field

subroutine set_row_field_int(row, field_n, value)
    character(len=*), intent(inout) :: row(:)
    integer, intent(inout) :: field_n
    integer, intent(in) :: value

    field_n = field_n + 1
    write(row(field_n), '(I0)') value
end subroutine set_row_field_int

subroutine set_row_field_real(row, field_n, value)
    character(len=*), intent(inout) :: row(:)
    integer, intent(inout) :: field_n
    real(rk), intent(in) :: value

    field_n = field_n + 1
    row(field_n) = ftoa(value)
end subroutine set_row_field_real

subroutine set_row_field_string(row, field_n, value)
    character(len=*), intent(inout) :: row(:)
    integer, intent(inout) :: field_n
    character(len=*), intent(in) :: value

    field_n = field_n + 1
    row(field_n) = trim(value)
end subroutine set_row_field_string

subroutine set_row_field_logical(row, field_n, value)
    character(len=*), intent(inout) :: row(:)
    integer, intent(inout) :: field_n
    logical, intent(in) :: value

    field_n = field_n + 1
    row(field_n) = btoa(value)
end subroutine set_row_field_logical

subroutine print_substep_bottom_diagnostics(date, hr, step, dt_hr, i, cell, layer, has_wt_data, &
                                          & h, psi, theta, kr, k_sat, q_bot, q_bot_free_drainage)
    character(len=10), intent(in) :: date
    integer, intent(in) :: hr, step, i, cell, layer
    logical, intent(in) :: has_wt_data
    real(rk), intent(in) :: dt_hr, h, psi, theta, kr, k_sat, q_bot, q_bot_free_drainage
    integer :: unit, has_wt_data_flag
    character(len=:), allocatable :: line

    if (.not. any(files%name == 'substep_bottom_diag.txt' .and. files%is_enabled)) return

    unit = get_unit_by_filename('substep_bottom_diag.txt', files)
    has_wt_data_flag = merge(1, 0, has_wt_data)
    call append_output_field(line, text_output_field(date))
    call append_output_field(line, int_output_field(hr))
    call append_output_field(line, int_output_field(step))
    call append_output_field(line, real_output_field(dt_hr, '(F8.4)'))
    call append_output_field(line, int_output_field(i))
    call append_output_field(line, int_output_field(cell))
    call append_output_field(line, int_output_field(layer))
    call append_output_field(line, int_output_field(has_wt_data_flag))
    call append_output_field(line, real_output_field(h, '(F10.4)'))
    call append_output_field(line, real_output_field(psi, '(ES14.6)'))
    call append_output_field(line, real_output_field(theta, '(F10.6)'))
    call append_output_field(line, real_output_field(kr, '(F10.6)'))
    call append_output_field(line, real_output_field(k_sat, '(F10.6)'))
    call append_output_field(line, real_output_field(q_bot, '(F10.6)'))
    call append_output_field(line, real_output_field(q_bot_free_drainage, '(F10.6)'))
    write(unit, '(A)') trim(line)
end subroutine print_substep_bottom_diagnostics

subroutine print_hourly_storage_diagnostics(date, hr, hr_fracs, cell, layer, psi, theta,         &
                                          & dt_dpsi_analytic, dt_dpsi_fd, dt_dpsi_solver,       &
                                          & dh_dpsi, net_layer_in)
    character(len=10), intent(in) :: date
    integer, intent(in) :: hr, hr_fracs, cell, layer
    real(rk), intent(in) :: psi, theta, dt_dpsi_analytic, dt_dpsi_fd, dt_dpsi_solver
    real(rk), intent(in) :: dh_dpsi, net_layer_in
    integer :: unit
    character(len=:), allocatable :: line

    if (.not. any(files%name == 'hourly_storage_diag.txt' .and. files%is_enabled)) return

    unit = get_unit_by_filename('hourly_storage_diag.txt', files)
    call append_output_field(line, text_output_field(date))
    call append_output_field(line, int_output_field(hr))
    call append_output_field(line, int_output_field(hr_fracs))
    call append_output_field(line, int_output_field(cell))
    call append_output_field(line, int_output_field(layer))
    call append_output_field(line, real_output_field(psi, '(ES14.6)'))
    call append_output_field(line, real_output_field(theta, '(F10.6)'))
    call append_output_field(line, real_output_field(dt_dpsi_analytic, '(ES14.6)'))
    call append_output_field(line, real_output_field(dt_dpsi_fd, '(ES14.6)'))
    call append_output_field(line, real_output_field(dt_dpsi_solver, '(ES14.6)'))
    call append_output_field(line, real_output_field(dh_dpsi, '(ES14.6)'))
    call append_output_field(line, real_output_field(net_layer_in, '(F10.4)'))
    write(unit, '(A)') trim(line)
end subroutine print_hourly_storage_diagnostics

subroutine print_solver_trace(date, hr, step, dt_hr, i, cell, ls_iter, used_fallback, omega, &
                            & old_res_norm, new_res_norm,                                      &
                            & diff_h_max, diff_p, diff_b, max_layer_res, max_dpsi_raw, max_dpsi_used)
    character(len=10), intent(in) :: date
    integer, intent(in) :: hr, step, i, cell, ls_iter, used_fallback
    real(rk), intent(in) :: dt_hr, omega, old_res_norm, new_res_norm
    real(rk), intent(in) :: diff_h_max, diff_p, diff_b, max_layer_res
    real(rk), intent(in) :: max_dpsi_raw, max_dpsi_used
    integer :: unit
    real(rk) :: residual_ratio
    character(len=:), allocatable :: line

    if (.not. any(files%name == 'solver_trace.txt' .and. files%is_enabled)) return

    unit = get_unit_by_filename('solver_trace.txt', files)
    residual_ratio = new_res_norm / max(old_res_norm, tiny(1._rk))

    call append_output_field(line, text_output_field(date))
    call append_output_field(line, int_output_field(hr))
    call append_output_field(line, int_output_field(step))
    call append_output_field(line, real_output_field(dt_hr, '(F8.4)'))
    call append_output_field(line, int_output_field(i))
    call append_output_field(line, int_output_field(cell))
    call append_output_field(line, int_output_field(ls_iter))
    call append_output_field(line, int_output_field(used_fallback))
    call append_output_field(line, real_output_field(omega, '(F8.4)'))
    call append_output_field(line, real_output_field(old_res_norm, '(ES14.6)'))
    call append_output_field(line, real_output_field(new_res_norm, '(ES14.6)'))
    call append_output_field(line, real_output_field(residual_ratio, '(F10.4)'))
    call append_output_field(line, real_output_field(diff_h_max, '(ES14.6)'))
    call append_output_field(line, real_output_field(diff_p, '(ES14.6)'))
    call append_output_field(line, real_output_field(diff_b, '(ES14.6)'))
    call append_output_field(line, real_output_field(max_layer_res, '(ES14.6)'))
    call append_output_field(line, real_output_field(max_dpsi_raw, '(ES14.6)'))
    call append_output_field(line, real_output_field(max_dpsi_used, '(ES14.6)'))
    write(unit, '(A)') trim(line)
end subroutine print_solver_trace

subroutine prepare_output_files(cell_i, network_links)
    type(cell_information), intent(in) :: cell_i(:)
    type(link_info), intent(in), optional :: network_links(:)
    integer :: i
    print *, ''
    call logi('Preparing output files...')

    ! Sets name, columns names, path and other information for each output file
    call gather_output_info(cell_i, files, network_links)

    ! According to simulation options decides which files need to be printed (file%enabled = .true.)
    call apply_output_policy(files, arg%verbose, arg%succint)

    do i = 1, size(files)
        if (.not. files(i)%is_enabled) cycle
        call ensure_output_subfolder(files(i)%path)
        call open_output_file(i)
    end do
    call cache_output_units()
    call write_control_cell_parameter_files(cell_i)

    call logi('Output files are ready!')
end subroutine prepare_output_files

subroutine cache_output_units()
    integer :: c, link_idx
    character(len=32) :: file_name

    spatial_et0_unit = get_enabled_unit_or_zero('et0.csv')
    spatial_irr_unit = get_enabled_unit_or_zero('irrigation.csv')
    spatial_t_act_unit = get_enabled_unit_or_zero('transpiration_actual.csv')
    spatial_t_pot_unit = get_enabled_unit_or_zero('transpiration_potential.csv')
    spatial_evap_unit = get_enabled_unit_or_zero('evaporation.csv')

    allocate(balance_unit_by_cell(opts%tot_cells))
    allocate(pheno_unit_by_cell(opts%tot_cells))
    balance_unit_by_cell(:) = 0
    pheno_unit_by_cell(:) = 0

    do c = 1, opts%tot_cells
        write(file_name, '("balance_",I0,".csv")') c
        balance_unit_by_cell(c) = get_enabled_unit_or_zero(trim(file_name))

        write(file_name, '("pheno_",I0,".csv")') c
        pheno_unit_by_cell(c) = get_enabled_unit_or_zero(trim(file_name))
    end do

    if (allocated(network_flow_unit_by_link)) deallocate(network_flow_unit_by_link)
    allocate(network_flow_unit_by_link(count_network_flow_files()))
    network_flow_unit_by_link(:) = 0

    link_idx = 0
    do c = 1, size(files)
        if (index(trim(files(c)%name), 'network'//trim(delimiter)//'link_') /= 1) cycle
        link_idx = link_idx + 1
        if (files(c)%is_enabled) network_flow_unit_by_link(link_idx) = files(c)%unit
    end do
end subroutine cache_output_units

! Fills the file() array. Currently hardcoded, but could be read from a database in the future. Todo?
subroutine gather_output_info(cell_i, files_list, network_links)
    type(cell_information), intent(in) :: cell_i(:)
    type(output_file), allocatable, intent(out) :: files_list(:)
    type(link_info), intent(in), optional :: network_links(:)

    integer :: c, j, link_idx
    character(len=32), allocatable :: cols(:)
    character(len=64) :: name

    allocate(files_list(0))

    if (opts%print_spatial_et0) call append_spatial_output_info(files_list, 'et0.csv')
    if (opts%print_spatial_irrigation) call append_spatial_output_info(files_list, 'irrigation.csv')
    if (opts%print_spatial_transpiration_actual) &
        & call append_spatial_output_info(files_list, 'transpiration_actual.csv')
    if (opts%print_spatial_transpiration_potential) &
        & call append_spatial_output_info(files_list, 'transpiration_potential.csv')
    if (opts%print_spatial_evaporation) call append_spatial_output_info(files_list, 'evaporation.csv')

    ! control-cells files
    do c = 1, opts%tot_cells

        if (is_control_cell(c)) then

            name = ('parameters_' // itoa(c) // '.csv')
            cols = [character(len=32) :: 'section', 'parameter', 'index', 'value', 'unit']
            call append_output_file_info(files_list, name, cols, is_essential=.true., subfolder=control_output_folder)

            name = ('pheno_' // itoa(c) // '.csv')
            cols = [character(len=32) :: 'DoS', 'date', 'ET0 (mm)', 'is_growing', 'crop id', 'GDD', 'height (m)', &
                &                     'LAI', 'kcb', 'root_z', 'cn_pheno'                                       ]
            call append_output_file_info(files_list, name, cols, is_essential=.true., subfolder=control_output_folder)

        end if

        name = ('balance_' // itoa(c) // '.csv')
        cols = [character(len=32) :: 'DoS', 'Date', 'pond height (mm)', 'irrigation (mm)',    &
            &                     'rain (mm)', 'intercept. (mm)', 'runoff (mm)',              &
            &                     'Infiltr. (mm)', 'Evap. (mm)', 'Pref.bottom(mm)']
        do j = 1, soil_db(cell_i(c)%soil_id)%num_layers
            cols = [character(len=32) :: cols, 'Theta'//itoa(j)//'(m3/m3)']
            cols = [character(len=32) :: cols, 'Wcont.'//itoa(j)//'(mm)']
            cols = [character(len=32) :: cols, 'Phead'//itoa(j)//'(mm)']
            cols = [character(len=32) :: cols, 'Tran.'//itoa(j)//'(mm)']
            cols = [character(len=32) :: cols, 'Perc.'//itoa(j)//'(mm)']
            cols = [character(len=32) :: cols, 'Pref.received.'//itoa(j)//'(mm)']
        end do
        if (is_control_cell(c)) then
            call append_output_file_info(files_list, name, cols, is_essential=.true., subfolder=control_output_folder)
        end if

    end do

    if (opts%use_water_availability .and. present(network_links)) then
        cols = [character(len=32) :: 'DoS', 'Date', 'link id', 'from node', 'to node', 'flow (m3/s)']
        do link_idx = 1, size(network_links)
            name = 'network' // trim(delimiter) // 'link_' // itoa(network_links(link_idx)%id) // '.csv'
            call append_output_file_info(files_list, name, cols, is_essential=.true.)
        end do
    end if
end subroutine gather_output_info

subroutine write_control_cell_parameter_files(cell_i)
    type(cell_information), intent(in) :: cell_i(:)

    integer :: c, hour, layer, crop_n, year, unit
    character(len=64) :: name

    do c = 1, size(cell_i)
        if (.not. is_control_cell(c)) cycle

        name = 'parameters_'//itoa(c)//'.csv'
        unit = get_enabled_unit_or_zero(trim(name))
        if (unit == 0) cycle

        ! Record the global preferential-flow configuration alongside the cell-specific
        ! inputs so balance files remain reproducible after parameters are recalibrated.
        call write_parameter_row(unit, 'settings', 'use_preferential_flow', '', btoa(opts%use_preferential_flow), '-')
        call write_parameter_row(unit, 'parameters', 'preferential_flow_max_rate', '', &
                               & ftoa(pars%pf_max_rate), 'mm/h')
        call write_parameter_row(unit, 'parameters', 'preferential_flow_pond_threshold', '', &
                               & ftoa(pars%pf_pond_threshold), 'mm')
        call write_parameter_row(unit, 'parameters', 'preferential_flow_profile_bypass_fraction', '', &
                               & ftoa(pars%pf_bypass_fraction), '-')

        call write_parameter_row(unit, 'cell_info', 'cell_id', '', itoa(c), '-')
        call write_parameter_row(unit, 'cell_info', 'soil_id', '', itoa(cell_i(c)%soil_id), '-')
        call write_parameter_row(unit, 'cell_info', 'landuse_id', '', itoa(cell_i(c)%landuse_id), '-')
        call write_parameter_row(unit, 'cell_info', 'iu_id', '', itoa(cell_i(c)%iu_id), '-')
        call write_parameter_row(unit, 'cell_info', 'irr_method', '', itoa(cell_i(c)%irr_method), '-')
        call write_parameter_row(unit, 'cell_info', 'slope', '', ftoa(cell_i(c)%slope), 'm/m')
        call write_parameter_row(unit, 'cell_info', 'latitude', '', ftoa(cell_i(c)%latitude), 'degrees')
        call write_parameter_row(unit, 'cell_info', 'altitude', '', ftoa(cell_i(c)%altitude), 'm')
        call write_parameter_row(unit, 'cell_info', 'area_m2', '', ftoa(cell_i(c)%area_m2), 'm2')
        call write_parameter_row(unit, 'cell_info', 'wtable_z', '', ftoa(cell_i(c)%wtable_z), 'm')
        call write_parameter_row(unit, 'cell_info', 'appl_eff', '', ftoa(cell_i(c)%appl_eff), '-')

        if (allocated(cell_i(c)%landuse_by_year)) then
            do year = lbound(cell_i(c)%landuse_by_year, 1), ubound(cell_i(c)%landuse_by_year, 1)
                call write_parameter_row(unit, 'cell_schedule', 'landuse_id', itoa(year), &
                                       & itoa(cell_i(c)%landuse_by_year(year)), '-')
                call write_parameter_row(unit, 'cell_schedule', 'irr_method', itoa(year), &
                                       & itoa(cell_i(c)%irr_method_by_year(year)), '-')
                call write_parameter_row(unit, 'cell_schedule', 'appl_eff', itoa(year), &
                                       & ftoa(cell_i(c)%appl_eff_by_year(year)), '-')
            end do
        end if

        call write_parameter_row(unit, 'soil_db', 'id', '', itoa(soil_db(cell_i(c)%soil_id)%id), '-')
        call write_parameter_row(unit, 'soil_db', 'num_layers', '', itoa(soil_db(cell_i(c)%soil_id)%num_layers), '-')
        call write_parameter_row(unit, 'soil_db', 'cn_group', '', itoa(soil_db(cell_i(c)%soil_id)%cn_group), '-')
        call write_parameter_row(unit, 'soil_db', 'tew', '', ftoa(soil_db(cell_i(c)%soil_id)%tew), 'mm')
        call write_parameter_row(unit, 'soil_db', 'rew', '', ftoa(soil_db(cell_i(c)%soil_id)%rew), 'mm')
        do layer = 1, soil_db(cell_i(c)%soil_id)%num_layers
            call write_parameter_row(unit, 'soil_db', 'thickness', itoa(layer), &
                                   & ftoa(soil_db(cell_i(c)%soil_id)%thickness(layer)), 'mm')
            call write_parameter_row(unit, 'soil_db', 'k_sat', itoa(layer), &
                                   & ftoa(soil_db(cell_i(c)%soil_id)%k_sat(layer)), 'mm/h')
            call write_parameter_row(unit, 'soil_db', 't_sat', itoa(layer), &
                                   & ftoa(soil_db(cell_i(c)%soil_id)%t_sat(layer)), 'm3/m3')
            call write_parameter_row(unit, 'soil_db', 't_fc', itoa(layer), &
                                   & ftoa(soil_db(cell_i(c)%soil_id)%t_fc(layer)), 'm3/m3')
            call write_parameter_row(unit, 'soil_db', 't_wp', itoa(layer), &
                                   & ftoa(soil_db(cell_i(c)%soil_id)%t_wp(layer)), 'm3/m3')
            call write_parameter_row(unit, 'soil_db', 't_res', itoa(layer), &
                                   & ftoa(soil_db(cell_i(c)%soil_id)%t_res(layer)), 'm3/m3')
            call write_parameter_row(unit, 'soil_db', 'vg_n', itoa(layer), &
                                   & ftoa(soil_db(cell_i(c)%soil_id)%vg(layer)%n), '-')
            call write_parameter_row(unit, 'soil_db', 'vg_m', itoa(layer), &
                                   & ftoa(soil_db(cell_i(c)%soil_id)%vg(layer)%m), '-')
            call write_parameter_row(unit, 'soil_db', 'vg_alpha', itoa(layer), &
                                   & ftoa(soil_db(cell_i(c)%soil_id)%vg(layer)%a), '1/mm')
        end do

        call write_parameter_row(unit, 'irr_db', 'id', '', itoa(irr_db(cell_i(c)%irr_method)%id), '-')
        call write_parameter_row(unit, 'irr_db', 'above_canopy', '', &
                               & btoa(irr_db(cell_i(c)%irr_method)%above_canopy), '-')
        call write_parameter_row(unit, 'irr_db', 'fw', '', ftoa(irr_db(cell_i(c)%irr_method)%fw), '-')
        call write_parameter_row(unit, 'irr_db', 'trigger', '', ftoa(irr_db(cell_i(c)%irr_method)%trigger), '-')
        call write_parameter_row(unit, 'irr_db', 'h_fixed', '', ftoa(irr_db(cell_i(c)%irr_method)%h_fixed), 'mm')
        call write_parameter_row(unit, 'irr_db', 'h_pond_max', '', ftoa(irr_db(cell_i(c)%irr_method)%h_pond_max), 'mm')
        call write_parameter_row(unit, 'irr_db', 'loss_a', '', ftoa(irr_db(cell_i(c)%irr_method)%loss_a), '-')
        call write_parameter_row(unit, 'irr_db', 'loss_b', '', ftoa(irr_db(cell_i(c)%irr_method)%loss_b), '-')
        call write_parameter_row(unit, 'irr_db', 'loss_c', '', ftoa(irr_db(cell_i(c)%irr_method)%loss_c), '-')
        do hour = 1, size(irr_db(cell_i(c)%irr_method)%irr_hours)
            call write_parameter_row(unit, 'irr_db', 'irr_hours', itoa(hour), &
                                   & ftoa(irr_db(cell_i(c)%irr_method)%irr_hours(hour)), '-')
        end do

        call write_parameter_row(unit, 'landuse_db', 'id', '', itoa(land_db(cell_i(c)%landuse_id)%id), '-')
        call write_parameter_row(unit, 'landuse_db', 'is_urban', '', btoa(land_db(cell_i(c)%landuse_id)%is_urban), '-')
        do crop_n = 1, size(land_db(cell_i(c)%landuse_id)%crop_ids)
            call write_parameter_row(unit, 'landuse_db', 'crop_id', itoa(crop_n), &
                                   & itoa(land_db(cell_i(c)%landuse_id)%crop_ids(crop_n)), '-')
            call write_crop_parameter_rows(unit, land_db(cell_i(c)%landuse_id)%crop_ids(crop_n))
        end do
        flush(unit)
    end do
end subroutine write_control_cell_parameter_files

subroutine write_crop_parameter_rows(unit, crop_id)
    integer, intent(in) :: unit, crop_id

    integer :: point
    character(len=:), allocatable :: section

    section = 'crop_db['//itoa(crop_id)//']'
    call write_parameter_row(unit, section, 'id', '', itoa(crop_db(crop_id)%id), '-')
    call write_parameter_row(unit, section, 'name', '', crop_db(crop_id)%name, '-')
    call write_parameter_row(unit, section, 'file_name', '', crop_db(crop_id)%file_name, '-')
    call write_parameter_row(unit, section, 'is_irrig', '', btoa(crop_db(crop_id)%is_irrig), '-')
    call write_parameter_row(unit, section, 'kc_b_needs_adj', '', btoa(crop_db(crop_id)%kc_b_needs_adj), '-')
    call write_parameter_row(unit, section, 'cn_class', '', itoa(crop_db(crop_id)%cn_class), '-')
    call write_parameter_row(unit, section, 'p_raw', '', ftoa(crop_db(crop_id)%p_raw), '-')
    call write_parameter_row(unit, section, 'root_distrib', '', ftoa(crop_db(crop_id)%root_distrib), '-')
    call write_parameter_row(unit, section, 'a_intercept', '', ftoa(crop_db(crop_id)%a_intercept), '-')

    call write_parameter_row(unit, section, 'sow_date_min', '', itoa(crop_db(crop_id)%sow_date_min), 'DoY')
    call write_parameter_row(unit, section, 'sow_temp', '', ftoa(crop_db(crop_id)%sow_temp), 'degC')
    call write_parameter_row(unit, section, 'sow_delay_max', '', itoa(crop_db(crop_id)%sow_delay_max), 'days')
    call write_parameter_row(unit, section, 'harv_date_max', '', itoa(crop_db(crop_id)%harv_date_max), 'DoY')
    call write_parameter_row(unit, section, 'harv_n_max', '', itoa(crop_db(crop_id)%harv_n_max), '-')
    call write_parameter_row(unit, section, 'crops_overlap', '', itoa(crop_db(crop_id)%crops_overlap), 'days')
    call write_parameter_row(unit, section, 'temp_base', '', ftoa(crop_db(crop_id)%temp_base), 'degC')
    call write_parameter_row(unit, section, 'temp_cutoff', '', ftoa(crop_db(crop_id)%temp_cutoff), 'degC')

    call write_parameter_row(unit, section, 'does_vern', '', btoa(crop_db(crop_id)%does_vern), '-')
    call write_parameter_row(unit, section, 'vern_min_temp', '', ftoa(crop_db(crop_id)%vern_min_temp), 'degC')
    call write_parameter_row(unit, section, 'vern_max_temp', '', ftoa(crop_db(crop_id)%vern_max_temp), 'degC')
    call write_parameter_row(unit, section, 'vern_fact_start', '', ftoa(crop_db(crop_id)%vern_fact_start), '-')
    call write_parameter_row(unit, section, 'vern_start_days', '', itoa(crop_db(crop_id)%vern_start_days), 'days')
    call write_parameter_row(unit, section, 'vern_end_days', '', itoa(crop_db(crop_id)%vern_end_days), 'days')
    call write_parameter_row(unit, section, 'vern_slope', '', ftoa(crop_db(crop_id)%vern_slope), '-')

    call write_parameter_row(unit, section, 'photo_class', '', itoa(crop_db(crop_id)%photo_class), '-')
    call write_parameter_row(unit, section, 'photo_min_hrs', '', ftoa(crop_db(crop_id)%photo_min_hrs), 'hours')
    call write_parameter_row(unit, section, 'photo_max_hrs', '', ftoa(crop_db(crop_id)%photo_max_hrs), 'hours')
    call write_parameter_row(unit, section, 'wat_prod', '', ftoa(crop_db(crop_id)%wat_prod), 'kg/m3')
    call write_parameter_row(unit, section, 'k_sink', '', ftoa(crop_db(crop_id)%k_sink), '-')
    call write_parameter_row(unit, section, 'temp_crit', '', ftoa(crop_db(crop_id)%temp_crit), 'degC')
    call write_parameter_row(unit, section, 'temp_lim', '', ftoa(crop_db(crop_id)%temp_lim), 'degC')
    call write_parameter_row(unit, section, 'hi', '', ftoa(crop_db(crop_id)%hi), '-')
    call write_parameter_row(unit, section, 'kyt', '', ftoa(crop_db(crop_id)%kyt), '-')
    call write_parameter_row(unit, section, 'ky1', '', ftoa(crop_db(crop_id)%ky1), '-')
    call write_parameter_row(unit, section, 'ky2', '', ftoa(crop_db(crop_id)%ky2), '-')
    call write_parameter_row(unit, section, 'ky3', '', ftoa(crop_db(crop_id)%ky3), '-')
    call write_parameter_row(unit, section, 'ky4', '', ftoa(crop_db(crop_id)%ky4), '-')

    do point = 1, size(crop_db(crop_id)%gdd_prog)
        call write_parameter_row(unit, section, 'gdd_prog', itoa(point), &
                               & ftoa(crop_db(crop_id)%gdd_prog(point)), 'degC day')
        call write_parameter_row(unit, section, 'lai_prog', itoa(point), &
                               & ftoa(crop_db(crop_id)%lai_prog(point)), 'm2/m2')
        call write_parameter_row(unit, section, 'kc_b_prog', itoa(point), &
                               & ftoa(crop_db(crop_id)%kc_b_prog(point)), '-')
        call write_parameter_row(unit, section, 'height_prog', itoa(point), &
                               & ftoa(crop_db(crop_id)%height_prog(point)), 'm')
        call write_parameter_row(unit, section, 'root_z_prog', itoa(point), &
                               & ftoa(crop_db(crop_id)%root_z_prog(point)), 'm')
        call write_parameter_row(unit, section, 'cn_prog', itoa(point), &
                               & ftoa(crop_db(crop_id)%cn_prog(point)), '-')
        call write_parameter_row(unit, section, 'ky_prog', itoa(point), &
                               & ftoa(crop_db(crop_id)%ky_prog(point)), '-')
        call write_parameter_row(unit, section, 'fc_prog', itoa(point), &
                               & ftoa(crop_db(crop_id)%fc_prog(point)), '-')
        call write_parameter_row(unit, section, 'r_stress', itoa(point), &
                               & ftoa(crop_db(crop_id)%r_stress(point)), '-')
    end do
end subroutine write_crop_parameter_rows

subroutine write_parameter_row(unit, section, parameter, index_value, value, unit_name)
    integer, intent(in) :: unit
    character(len=*), intent(in) :: section, parameter, index_value, value, unit_name
    character(len=:), allocatable :: line

    call append_output_field(line, section)
    call append_output_field(line, parameter)
    call append_output_field(line, index_value)
    call append_output_field(line, value)
    call append_output_field(line, unit_name)
    write(unit, '(A)') trim(line)
end subroutine write_parameter_row

subroutine append_spatial_output_info(files_list, name)
    type(output_file), allocatable, intent(inout) :: files_list(:)
    character(len=*), intent(in) :: name

    character(len=32), allocatable :: cols(:)
    integer :: cell

    allocate(cols(2 + opts%tot_cells))
    cols(1) = 'date_start'
    cols(2) = 'date_end'
    do cell = 1, opts%tot_cells
        cols(cell + 2) = 'cell'//itoa(cell)
    end do

    call append_output_file_info(files_list, name, cols, is_essential=.true.)
end subroutine append_spatial_output_info

subroutine append_output_file_info(files_list, name, columns, is_essential, is_debug, subfolder)
    type(output_file), allocatable, intent(inout) :: files_list(:)
    character(len=*), intent(in) :: name
    character(len=*), intent(in) :: columns(:)
    logical, intent(in), optional :: is_essential, is_debug
    character(len=*), intent(in), optional :: subfolder

    type(output_file), allocatable :: tmp(:) ! todo: will this not work without using tmp?
    integer :: n

    n = size(files_list)
    allocate(tmp(n+1))
    if (n>0) tmp(1:n) = files_list

    tmp(n+1)%name         = name
    tmp(n+1)%col_names    = columns
    tmp(n+1)%is_essential = check_optional_flag(is_essential)
    tmp(n+1)%is_debug     = check_optional_flag(is_debug)

    if (present(subfolder)) then
        if (len_trim(subfolder) > 0) then
            tmp(n+1)%path = trim(paths%out_fold)//trim(subfolder)//trim(delimiter)//trim(name)
        else
            tmp(n+1)%path = trim(paths%out_fold)//trim(name)
        end if
    else
        tmp(n+1)%path = trim(paths%out_fold)//trim(name)
    end if

    call move_alloc(tmp, files_list)
end subroutine append_output_file_info

subroutine apply_output_policy(f, verbose, succinct)
  type(output_file), intent(inout) :: f(:)
  logical, intent(in) :: verbose, succinct
  integer :: i
  do i = 1, size(f)
    ! base rule: keep essential, drop debug unless verbose, drop non-essential if succinct
    f(i)%is_enabled = (f(i)%is_essential) .or. verbose .or. .not. f(i)%is_debug
    if (succinct .and. .not. f(i)%is_essential) f(i)%is_enabled = .false.
  end do
end subroutine apply_output_policy

! Opens the specified output file in "replace" mode; then, writes a comment line and column headers
subroutine open_output_file(i)
    integer, intent(in) :: i

    integer :: unit, j, ios
    character(len=256) :: header
    character(len=8)   :: date_ug ! ugly
    character(len=10)  :: time_ug
    character(len=10)  :: date_pr ! pretty
    character(len=5)   :: time_pr
    character(len=1024):: iomsg
    character(len=:), allocatable :: columns_string

    do
        open(newunit=unit, file=files(i)%path, status='replace', action='write', iostat=ios, iomsg=iomsg)
        if (ios == 0)                                    exit
        if (ask_retry_open_output(files(i)%path, iomsg)) cycle
        call pause_and_stop()
    end do
    if (ios /= 0) call pause_and_stop()
    files(i)%unit = unit

    ! Writes comment line
    call date_and_time(date_ug, time_ug)
    date_pr = date_ug(1:4)//'-'//date_ug(5:6)//'-'//date_ug(7:8)
    time_pr = time_ug(1:2)//':'//time_ug(3:4)
    header = "Generated on "//date_pr//" at "//time_pr//', within project "' // &
           & trim(opts%proj_name)//'", by IdrAgra '//VERSION
    write(unit, '(A)') trim(header)

    ! Writes column headers
    do j = 1, size(files(i)%col_names)
        call append_output_field(columns_string, files(i)%col_names(j))
    end do
    write(unit, '(A)') trim(columns_string)
end subroutine open_output_file

subroutine ensure_output_subfolder(file_path)
    character(len=*), intent(in) :: file_path

    character(len=150) :: folder
    integer :: i

    i = index(trim(file_path), trim(delimiter), back=.true.)
    if (i <= len_trim(paths%out_fold)) return

    folder = file_path(1:i-1)
    if (os == "Windows" .or. os == 'W') then
        call execute_command_line('if not exist "'//trim(folder)//'" mkdir "'//trim(folder)//'"')
    else
        call execute_command_line('mkdir -p "'//trim(folder)//'"')
    end if
end subroutine ensure_output_subfolder

logical function ask_retry_open_output(path, iomsg) result(should_retry)
    character(len=*), intent(in) :: path, iomsg
    integer :: ios, unit
    character(len=:), allocatable :: tty
    character(len=32) :: answer

    should_retry = .false.
    call logw('Could not open output file "'//trim(path)//'": '//trim(iomsg))
    write(*, '(A)') 'The file may be open in another program.'
    write(*, '(A)') 'Close it, then type Y to retry opening it. Type N to stop.'
    flush(output_unit)

    if (len_trim(os) == 0) call get_os_information()

    if (index(os(1:len_trim(os)), 'Windows') > 0) then
        tty = 'CONIN$'
    else
        tty = '/dev/tty'
    end if

    open(newunit=unit, file=tty, status='old', action='read', iostat=ios)
    if (ios /= 0) then
        read(*, '(A)', iostat=ios) answer
    else
        read(unit, '(A)', iostat=ios) answer
        close(unit)
    end if
    if (ios /= 0) return

    answer = lower_case(trim(adjustl(answer)))
    should_retry = answer == 'y' .or. answer == 'yes'
end function ask_retry_open_output

subroutine print_final_condition(soil_stat)
    type(soil_status), intent(in) :: soil_stat(:)
    integer :: i, j
    call logi("Printing final condition for control cell(s)...")
    do i = 1, opts%tot_cells
        if (is_control_cell(i)) then ! only prints condition if cell ID is found within options%control_cells()
            print *, ''
            print *, "Cell", itop(i)
            print *, "Pond height:", ftop(soil_stat(i)%h_pond)
            do j = 1, size(soil_stat(i)%lyr)
                print *, "Moisture in layer ", itoa(j), ":", ftop(soil_stat(i)%lyr(j)%h)
            end do
        end if
    end do
end subroutine print_final_condition

subroutine write_control_cells_outputs(dos, date, soil, weather, h_irr_day, s_id, crop_ts)
    integer, intent(in) :: dos, s_id(:)
    character(len=10), intent(in) :: date
    type(weather_time_series), intent(in) :: weather
    type(soil_status), intent(in) :: soil(:)
    real(rk), intent(in) :: h_irr_day(:)
    type(crop_time_series), intent(in) :: crop_ts

    call write_control_cell_balance(dos, date, soil, weather, h_irr_day, s_id)
    call write_control_cell_pheno(dos, date, crop_ts, weather%et0(:, dos))
end subroutine write_control_cells_outputs

subroutine write_control_cell_balance(dos, date, soil, weather, h_irr_day, s_id)
    integer, intent(in) :: dos, s_id(:)
    character(len=10), intent(in) :: date
    type(weather_time_series), intent(in) :: weather
    type(soil_status), intent(in) :: soil(:)
    real(rk), intent(in) :: h_irr_day(:)

    integer :: cell, lyr_n, cell_balance_unit, max_field_n
    integer :: field_n
    character(len=32), allocatable :: val(:)

    max_field_n = 10 + 6 * maxval(soil_db(:)%num_layers)
    allocate(val(max_field_n))

    do cell = 1, opts%tot_cells
        cell_balance_unit = 0
        if (allocated(balance_unit_by_cell)) cell_balance_unit = balance_unit_by_cell(cell)

        if (cell_balance_unit == 0) cycle

        field_n = 0
        call set_row_field(val, field_n, dos)                             ! day of simulation
        call set_row_field(val, field_n, date)                            ! date
        call set_row_field(val, field_n, soil(cell)%h_pond)               ! pond height
        call set_row_field(val, field_n, h_irr_day(cell))                 ! irrigation
        call set_row_field(val, field_n, weather%h_rain(cell, dos))       ! rain
        call set_row_field(val, field_n, soil(cell)%h_intercept)          ! canopy interception
        call set_row_field(val, field_n, soil(cell)%h_runoff)             ! runoff
        call set_row_field(val, field_n, sum(soil(cell)%h_inf_24))        ! matrix infiltration into the first layer
        call set_row_field(val, field_n, sum(soil(cell)%h_e_24))          ! evaporation (soil + pond)
        call set_row_field(val, field_n, &
            & sum(soil(cell)%h_preferential_flow_bottom_24))              ! preferential flow routed below the profile

        do lyr_n = 1, size(soil(cell)%lyr)
            call set_row_field(val, field_n, &
                & soil(cell)%lyr(lyr_n)%h / soil_db(s_id(cell))%thickness(lyr_n)) ! volumetric water content in layer
            call set_row_field(val, field_n, soil(cell)%lyr(lyr_n)%h)             ! water content in layer
            call set_row_field(val, field_n, soil(cell)%lyr(lyr_n)%psi)           ! pressure head in layer
            call set_row_field(val, field_n, sum(soil(cell)%lyr(lyr_n)%h_t_24))   ! transpiration from layer
            call set_row_field(val, field_n, sum(soil(cell)%lyr(lyr_n)%h_perc_24))! matrix percolation from layer
            call set_row_field(val, field_n, &
                & sum(soil(cell)%lyr(lyr_n)%h_preferential_flow_received_24))      ! preferential flow deposited into layer
        end do
        if (cell_balance_unit /= 0) call write_row_to_unit(cell_balance_unit, val(1:field_n))
    end do
end subroutine write_control_cell_balance

subroutine write_control_cell_pheno(dos, date, crop_ts, et0_day)
    integer, intent(in) :: dos
    character(len=10), intent(in) :: date
    type(crop_time_series), intent(in) :: crop_ts
    real(rk), intent(in) :: et0_day(:)
    integer :: cell, i, unit, field_n
    character(len=32) :: val(11)
    do i = 1, size(opts%control_cells)
        cell = opts%control_cells(i)
        unit = 0
        if (allocated(pheno_unit_by_cell)) unit = pheno_unit_by_cell(cell)
        if (unit == 0) cycle

        field_n = 0
        call set_row_field(val, field_n, dos)                          ! day of simulation
        call set_row_field(val, field_n, date)                         ! date
        call set_row_field(val, field_n, et0_day(cell))                ! daily reference ET
        call set_row_field(val, field_n, crop_ts%is_growing(cell, dos))! is the crop growing?
        call set_row_field(val, field_n, crop_ts%id(cell, dos))        ! crop id
        call set_row_field(val, field_n, crop_ts%gdd(cell, dos))       ! growing degree days
        call set_row_field(val, field_n, crop_ts%height(cell, dos))    ! crop height
        call set_row_field(val, field_n, crop_ts%lai(cell, dos))       ! leaf area index
        call set_row_field(val, field_n, crop_ts%kc_b(cell, dos))      ! basal crop coefficient
        call set_row_field(val, field_n, crop_ts%root_z(cell, dos))    ! root depth
        call set_row_field(val, field_n, crop_ts%cn_pheno(cell, dos))  ! cn pheno

        call write_row_to_unit(unit, val(1:field_n))
    end do
end subroutine write_control_cell_pheno

subroutine write_spatial_outputs(dos, date, soil, weather, h_irr_day, crop_ts)
    integer, intent(in) :: dos
    character(len=10), intent(in) :: date
    type(soil_status), intent(in) :: soil(:)
    type(weather_time_series), intent(in) :: weather
    real(rk), intent(in) :: h_irr_day(:)
    type(crop_time_series), intent(in) :: crop_ts

    integer :: cell

    if (.not. any_spatial_output_enabled()) return

    call ensure_spatial_output_buffers(date, dos)

    do cell = 1, opts%tot_cells
        if (spatial_et0_unit /= 0) spatial_et0(cell) = spatial_et0(cell) + weather%et0(cell, dos)
        if (spatial_irr_unit /= 0) spatial_irr(cell) = spatial_irr(cell) + h_irr_day(cell)
        if (spatial_t_act_unit /= 0) spatial_t_act(cell) = spatial_t_act(cell) + get_actual_transpiration(soil(cell))
        if (spatial_t_pot_unit /= 0) &
            & spatial_t_pot(cell) = spatial_t_pot(cell) + crop_ts%kc_b(cell, dos) * weather%et0(cell, dos)
        if (spatial_evap_unit /= 0) spatial_evap(cell) = spatial_evap(cell) + sum(soil(cell)%h_e_24)
    end do

    if (should_flush_spatial_outputs(dos, date)) call flush_spatial_outputs(date)
end subroutine write_spatial_outputs

logical function any_spatial_output_enabled() result(enabled)
    enabled = spatial_et0_unit /= 0 .or. spatial_irr_unit /= 0 .or. spatial_t_act_unit /= 0 .or. &
            & spatial_t_pot_unit /= 0 .or. spatial_evap_unit /= 0
end function any_spatial_output_enabled

subroutine ensure_spatial_output_buffers(date, dos)
    character(len=10), intent(in) :: date
    integer, intent(in) :: dos

    if (.not. allocated(spatial_irr)) then
        allocate(spatial_irr(opts%tot_cells), spatial_t_act(opts%tot_cells), spatial_t_pot(opts%tot_cells), &
               & spatial_evap(opts%tot_cells), spatial_et0(opts%tot_cells))
        call clear_spatial_output_buffers()
    end if
    if (spatial_start_dos == 0) then
        spatial_start_date = date
        spatial_start_dos = dos
    end if
end subroutine ensure_spatial_output_buffers

subroutine clear_spatial_output_buffers()
    if (allocated(spatial_irr)) spatial_irr = 0._rk
    if (allocated(spatial_t_act)) spatial_t_act = 0._rk
    if (allocated(spatial_t_pot)) spatial_t_pot = 0._rk
    if (allocated(spatial_evap)) spatial_evap = 0._rk
    if (allocated(spatial_et0)) spatial_et0 = 0._rk
    spatial_start_date = ''
    spatial_start_dos = 0
end subroutine clear_spatial_output_buffers

function get_actual_transpiration(soil) result(h_t)
    type(soil_status), intent(in) :: soil
    real(rk) :: h_t
    integer :: lyr_n

    h_t = 0._rk
    do lyr_n = 1, size(soil%lyr)
        h_t = h_t + sum(soil%lyr(lyr_n)%h_t_24)
    end do
end function get_actual_transpiration

logical function should_flush_spatial_outputs(dos, date) result(should_flush)
    integer, intent(in) :: dos
    character(len=10), intent(in) :: date

    type(date_type) :: current_date, next_date

    current_date = parse_date(date)
    should_flush = current_date%year == opts%end_date%year .and. &
                 & current_date%month == opts%end_date%month .and. &
                 & current_date%day == opts%end_date%day
    if (should_flush) return

    select case (trim(opts%time_step))
        case('daily')
            should_flush = .true.
        case('weekly')
            should_flush = mod(dos - spatial_start_dos + 1, 7) == 0
        case('monthly')
            next_date = add_days(current_date, 1)
            should_flush = next_date%month /= current_date%month
        case('yearly')
            next_date = add_days(current_date, 1)
            should_flush = next_date%year /= current_date%year
        case('custom')
            should_flush = mod(dos - spatial_start_dos + 1, opts%output_every_days) == 0
        case default
            should_flush = .true.
    end select
end function should_flush_spatial_outputs

subroutine flush_spatial_outputs(date)
    character(len=10), intent(in) :: date

    if (spatial_et0_unit /= 0) call write_spatial_output_row(spatial_et0_unit, 'et0.csv', spatial_et0, date)
    if (spatial_irr_unit /= 0) call write_spatial_output_row(spatial_irr_unit, 'irrigation.csv', spatial_irr, date)
    if (spatial_t_act_unit /= 0) &
        & call write_spatial_output_row(spatial_t_act_unit, 'transpiration_actual.csv', spatial_t_act, date)
    if (spatial_t_pot_unit /= 0) &
        & call write_spatial_output_row(spatial_t_pot_unit, 'transpiration_potential.csv', spatial_t_pot, date)
    if (spatial_evap_unit /= 0) call write_spatial_output_row(spatial_evap_unit, 'evaporation.csv', spatial_evap, date)

    call clear_spatial_output_buffers()
end subroutine flush_spatial_outputs

subroutine write_spatial_output_row(unit, file_name, values, end_date)
    integer, intent(in) :: unit
    character(len=*), intent(in) :: file_name, end_date
    real(rk), intent(in) :: values(:)

    integer :: cell, field_n
    character(len=32), allocatable :: val(:)

    allocate(val(2 + opts%tot_cells))
    field_n = 0
    call set_row_field(val, field_n, spatial_start_date)
    call set_row_field(val, field_n, end_date)
    do cell = 1, opts%tot_cells
        call set_row_field(val, field_n, values(cell))
    end do

    call write_row_to_unit(unit, val(1:field_n), file_name)
end subroutine write_spatial_output_row

subroutine write_network_link_flows(dos, date, links, q_link_flow)
    integer, intent(in) :: dos
    character(len=10), intent(in) :: date
    type(link_info), intent(in) :: links(:)
    real(rk), intent(in) :: q_link_flow(:)

    integer :: link_idx, unit, field_n
    character(len=32) :: val(6)

    if (.not. allocated(network_flow_unit_by_link)) return

    do link_idx = 1, min(size(links), size(q_link_flow), size(network_flow_unit_by_link))
        unit = network_flow_unit_by_link(link_idx)
        if (unit == 0) cycle

        field_n = 0
        call set_row_field(val, field_n, dos)
        call set_row_field(val, field_n, date)
        call set_row_field(val, field_n, links(link_idx)%id)
        call set_row_field(val, field_n, links(link_idx)%from_node)
        call set_row_field(val, field_n, links(link_idx)%to_node)
        call set_row_field(val, field_n, q_link_flow(link_idx))

        call write_row_to_unit(unit, val(1:field_n))
    end do
end subroutine write_network_link_flows

subroutine write_nonconvergence_diagnostics(nonconvergence_counts, cell_hour_counts)
    integer(kind=8), intent(in) :: nonconvergence_counts(:), cell_hour_counts(:)
    integer :: cell
    real(rk) :: share
    character(len=:), allocatable :: line

    if (.not. is_output_enabled('nonconvergence_diag.txt', files)) return

    do cell = 1, size(nonconvergence_counts)
        if (cell_hour_counts(cell) > 0_8) then
            share = 100._rk * real(nonconvergence_counts(cell), rk) / real(cell_hour_counts(cell), rk)
        else
            share = 0._rk
        end if

        if (allocated(line)) deallocate(line)
        call append_output_field(line, int_output_field(cell))
        call append_output_field(line, int8_output_field(nonconvergence_counts(cell)))
        call append_output_field(line, int8_output_field(cell_hour_counts(cell)))
        call append_output_field(line, real_output_field(share, '(F8.4)'))
        write(get_unit_by_filename('nonconvergence_diag.txt', files), '(A)') trim(line)
    end do
end subroutine write_nonconvergence_diagnostics

subroutine write_row_to_unit(unit, row_parts, file_name)
    integer, intent(in) :: unit
    character(len=*), intent(in) :: row_parts(:)
    character(len=*), intent(in), optional :: file_name
    integer :: i, ios

    do i = 1, size(row_parts)
        if (i == 1) then
            write(unit, '(A)', advance='no', iostat=ios) trim(row_parts(i))
        else
            write(unit, '(A)', advance='no', iostat=ios) opts%separator//trim(row_parts(i))
        end if
    end do
    if (ios /= 0) then
        if (present(file_name)) then
            call loge('Could not write row in out file "'//trim(file_name)//'" (ios /= 0).')
        else
            call loge('Could not write row in output unit '//itoa(unit)//' (ios /= 0).')
        end if
    end if
    write(unit, *) ! Newline at the end (needed because other write statements have advance='no')
end subroutine write_row_to_unit

logical function is_output_enabled(file_name, files_list) result(enabled)
    character(len=*), intent(in) :: file_name
    type(output_file), intent(in) :: files_list(:)
    integer :: idx

    idx = findloc(files_list%name, trim(file_name), dim=1)
    enabled = idx > 0
    if (enabled) enabled = files_list(idx)%is_enabled
end function is_output_enabled

function get_unit_by_filename(file_name, files_list) result(unit)
    character(len=*), intent(in) :: file_name
    type(output_file), intent(in) :: files_list(:)
    integer :: unit, i

    do i = 1, size(files_list)
        if (trim(files_list(i)%name) == trim(file_name)) then
            unit = files_list(i)%unit
            return
        end if
    end do
    call loge('File '//trim(file_name)//' was not found in the output files list!')
    unit = 0
end function get_unit_by_filename

function get_enabled_unit_or_zero(file_name) result(unit)
    character(len=*), intent(in) :: file_name
    integer :: unit, i

    unit = 0
    do i = 1, size(files)
        if (trim(files(i)%name) == trim(file_name)) then
            if (files(i)%is_enabled) unit = files(i)%unit
            return
        end if
    end do
end function get_enabled_unit_or_zero

function count_network_flow_files() result(n)
    integer :: n, i

    n = 0
    do i = 1, size(files)
        if (index(trim(files(i)%name), 'network'//trim(delimiter)//'link_') == 1) n = n + 1
    end do
end function count_network_flow_files

subroutine close_output_files()
    integer :: i
    do i = 1, size(files)
        if (files(i)%is_enabled .and. files(i)%unit /= 0) close(files(i)%unit)
    end do
    if (allocated(balance_unit_by_cell)) deallocate(balance_unit_by_cell)
    if (allocated(pheno_unit_by_cell)) deallocate(pheno_unit_by_cell)
    if (allocated(network_flow_unit_by_link)) deallocate(network_flow_unit_by_link)
    if (allocated(spatial_irr)) deallocate(spatial_irr, spatial_t_act, spatial_t_pot, spatial_evap, spatial_et0)
    spatial_et0_unit = 0
    spatial_irr_unit = 0
    spatial_t_act_unit = 0
    spatial_t_pot_unit = 0
    spatial_evap_unit = 0
    spatial_start_dos = 0
    spatial_start_date = ''
end subroutine close_output_files

end module mod_output
