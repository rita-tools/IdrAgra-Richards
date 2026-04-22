module mod_output
use, intrinsic :: iso_fortran_env, only: output_unit
use mod_soil, only: soil_status
use mod_cell, only: cell_information
use mod_settings, only: opts, paths, arg, is_control_cell
use mod_weather, only: weather_time_series
use mod_databases, only: soil_db, land_db
use mod_technical, only: os, get_os_information
use mod_utility, only: rk, itop, ftop, add_to_array, check_optional_flag, itoa, ftoa, btoa, no_value_i, &
                     & lower_case, pause_and_stop
use mod_crop, only: crop_time_series
use mod_logger, only: loge, logw, logi
implicit none
private
public :: print_final_condition, print_iterations_log, print_balance_diagnostics, &
        & print_solver_trace, print_substep_bottom_diagnostics, print_hourly_storage_diagnostics,     &
        & prepare_output_files, write_balance, write_control_cell_pheno,          &
        & write_control_cell_moisture, print_failure_tracker, close_output_files

#ifndef IDRAGRA_VERSION
#define IDRAGRA_VERSION "unknown"
#endif

#ifndef IDRAGRA_BUILD_DATE
#define IDRAGRA_BUILD_DATE "unknown"
#endif

character(len=*), parameter :: VERSION = IDRAGRA_VERSION

type output_file
    integer :: unit
    character(len=150) :: path
    character(len=32) :: name
    logical :: is_debug = .false.                  ! if .true., the file is only generated in verbose mode
    logical :: is_essential = .false.              ! if .true., the file is generated even in succint mode
    logical :: is_enabled                          ! Whether or not the file will be generated.
                                                  ! Depends on the flags above.
    character(len=32), allocatable :: col_names(:) ! Names of the columns used to print headers.
end type output_file
type(output_file), allocatable :: files(:) ! accessible throughout the module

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

subroutine print_iterations_log(date, hr, step, dt_hr, i, cell, h_new, h_old, h_0, h_perc, &
                              & h_t, h_e, h_inf_pond, h_rain)
    character(len=10), intent(in) :: date
    integer, intent(in) :: hr, step, i, cell
    real(rk), intent(in) :: dt_hr
    real(rk), intent(in) :: h_new(:), h_old(:), h_0(:), h_perc(:), h_t(:)
    real(rk), intent(in) :: h_e, h_inf_pond, h_rain
    integer :: unit, lyr_n
    character(len=:), allocatable :: line

    if (.not. any(files%name == 'iterations_log.txt' .and. files%is_enabled)) return

    unit = get_unit_by_filename('iterations_log.txt', files)
    do lyr_n = 1, size(h_new)
        if (allocated(line)) deallocate(line)
        call append_output_field(line, text_output_field(date))
        call append_output_field(line, int_output_field(hr))
        call append_output_field(line, int_output_field(step))
        call append_output_field(line, real_output_field(dt_hr, '(F8.4)'))
        call append_output_field(line, int_output_field(i))
        call append_output_field(line, int_output_field(cell))
        call append_output_field(line, int_output_field(lyr_n))
        call append_output_field(line, real_output_field(h_new(lyr_n), '(F10.4)'))
        call append_output_field(line, real_output_field(h_old(lyr_n), '(F10.4)'))
        call append_output_field(line, real_output_field(h_0(lyr_n), '(F10.4)'))
        call append_output_field(line, real_output_field(h_perc(lyr_n), '(F10.4)'))
        call append_output_field(line, real_output_field(h_t(lyr_n), '(F10.4)'))
        call append_output_field(line, real_output_field(h_e, '(F10.4)'))
        call append_output_field(line, real_output_field(h_inf_pond, '(F10.4)'))
        call append_output_field(line, real_output_field(h_rain, '(F10.4)'))
        write(unit, '(A)') trim(line)
    end do
end subroutine print_iterations_log

subroutine print_balance_diagnostics(date, hr, step, dt_hr, i, cell, storage_change, &
                                   & storage_change_picard, face_in, face_out, sink,    &
                                   & layer_residual, layer_residual_picard,             &
                                   & soil_change, soil_change_picard, pond_change,      &
                                   & surface_in, pond_evap, soil_evap, bottom_flux,     &
                                   & total_residual, total_residual_picard)
    character(len=10), intent(in) :: date
    integer, intent(in) :: hr, step, i, cell
    real(rk), intent(in) :: dt_hr
    real(rk), intent(in) :: storage_change(:), storage_change_picard(:)
    real(rk), intent(in) :: face_in(:), face_out(:), sink(:)
    real(rk), intent(in) :: layer_residual(:), layer_residual_picard(:)
    real(rk), intent(in) :: soil_change, soil_change_picard, pond_change, surface_in
    real(rk), intent(in) :: pond_evap, soil_evap, bottom_flux
    real(rk), intent(in) :: total_residual, total_residual_picard
    integer :: unit, lyr_n
    character(len=:), allocatable :: line

    if (.not. any(files%name == 'balance_diag.txt' .and. files%is_enabled)) return

    unit = get_unit_by_filename('balance_diag.txt', files)
    do lyr_n = 1, size(storage_change)
        if (allocated(line)) deallocate(line)
        call append_output_field(line, text_output_field(date))
        call append_output_field(line, int_output_field(hr))
        call append_output_field(line, int_output_field(step))
        call append_output_field(line, real_output_field(dt_hr, '(F8.4)'))
        call append_output_field(line, int_output_field(i))
        call append_output_field(line, int_output_field(cell))
        call append_output_field(line, int_output_field(lyr_n))
        call append_output_field(line, real_output_field(storage_change(lyr_n), '(F10.4)'))
        call append_output_field(line, real_output_field(storage_change_picard(lyr_n), '(F10.4)'))
        call append_output_field(line, real_output_field(face_in(lyr_n), '(F10.4)'))
        call append_output_field(line, real_output_field(face_out(lyr_n), '(F10.4)'))
        call append_output_field(line, real_output_field(sink(lyr_n), '(F10.4)'))
        call append_output_field(line, real_output_field(layer_residual(lyr_n), '(F10.4)'))
        call append_output_field(line, real_output_field(layer_residual_picard(lyr_n), '(F10.4)'))
        call append_output_field(line, real_output_field(soil_change, '(F10.4)'))
        call append_output_field(line, real_output_field(soil_change_picard, '(F10.4)'))
        call append_output_field(line, real_output_field(pond_change, '(F10.4)'))
        call append_output_field(line, real_output_field(surface_in, '(F10.4)'))
        call append_output_field(line, real_output_field(pond_evap, '(F10.4)'))
        call append_output_field(line, real_output_field(soil_evap, '(F10.4)'))
        call append_output_field(line, real_output_field(bottom_flux, '(F10.4)'))
        call append_output_field(line, real_output_field(total_residual, '(F10.4)'))
        call append_output_field(line, real_output_field(total_residual_picard, '(F10.4)'))
        write(unit, '(A)') trim(line)
    end do
end subroutine print_balance_diagnostics

subroutine print_substep_bottom_diagnostics(date, hr, step, dt_hr, i, cell, layer, use_head_bottom, &
                                          & h, psi, theta, kr, k_sat, q_bot, q_bot_free_drainage)
    character(len=10), intent(in) :: date
    integer, intent(in) :: hr, step, i, cell, layer
    logical, intent(in) :: use_head_bottom
    real(rk), intent(in) :: dt_hr, h, psi, theta, kr, k_sat, q_bot, q_bot_free_drainage
    integer :: unit, use_head_bottom_flag
    character(len=:), allocatable :: line

    if (.not. any(files%name == 'substep_bottom_diag.txt' .and. files%is_enabled)) return

    unit = get_unit_by_filename('substep_bottom_diag.txt', files)
    use_head_bottom_flag = merge(1, 0, use_head_bottom)
    call append_output_field(line, text_output_field(date))
    call append_output_field(line, int_output_field(hr))
    call append_output_field(line, int_output_field(step))
    call append_output_field(line, real_output_field(dt_hr, '(F8.4)'))
    call append_output_field(line, int_output_field(i))
    call append_output_field(line, int_output_field(cell))
    call append_output_field(line, int_output_field(layer))
    call append_output_field(line, int_output_field(use_head_bottom_flag))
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
                                          & c_theta_analytic, c_theta_fd, c_theta_solver,       &
                                          & storage_slope, net_layer_in)
    character(len=10), intent(in) :: date
    integer, intent(in) :: hr, hr_fracs, cell, layer
    real(rk), intent(in) :: psi, theta, c_theta_analytic, c_theta_fd, c_theta_solver
    real(rk), intent(in) :: storage_slope, net_layer_in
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
    call append_output_field(line, real_output_field(c_theta_analytic, '(ES14.6)'))
    call append_output_field(line, real_output_field(c_theta_fd, '(ES14.6)'))
    call append_output_field(line, real_output_field(c_theta_solver, '(ES14.6)'))
    call append_output_field(line, real_output_field(storage_slope, '(ES14.6)'))
    call append_output_field(line, real_output_field(net_layer_in, '(F10.4)'))
    write(unit, '(A)') trim(line)
end subroutine print_hourly_storage_diagnostics

subroutine print_solver_trace(date, hr, step, dt_hr, i, cell, ls_iter, used_fallback, omega, &
                            & old_res_norm, selected_res_norm, best_res_norm,                 &
                            & diff_h_max, diff_p, diff_b, max_layer_res, max_layer_res_picard,&
                            & max_dpsi_raw, max_dpsi_used)
    character(len=10), intent(in) :: date
    integer, intent(in) :: hr, step, i, cell, ls_iter, used_fallback
    real(rk), intent(in) :: dt_hr, omega, old_res_norm, selected_res_norm, best_res_norm
    real(rk), intent(in) :: diff_h_max, diff_p, diff_b, max_layer_res, max_layer_res_picard
    real(rk), intent(in) :: max_dpsi_raw, max_dpsi_used
    integer :: unit
    real(rk) :: residual_ratio
    character(len=:), allocatable :: line

    if (.not. any(files%name == 'solver_trace.txt' .and. files%is_enabled)) return

    unit = get_unit_by_filename('solver_trace.txt', files)
    residual_ratio = selected_res_norm / max(old_res_norm, tiny(1._rk))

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
    call append_output_field(line, real_output_field(selected_res_norm, '(ES14.6)'))
    call append_output_field(line, real_output_field(best_res_norm, '(ES14.6)'))
    call append_output_field(line, real_output_field(residual_ratio, '(F10.4)'))
    call append_output_field(line, real_output_field(diff_h_max, '(ES14.6)'))
    call append_output_field(line, real_output_field(diff_p, '(ES14.6)'))
    call append_output_field(line, real_output_field(diff_b, '(ES14.6)'))
    call append_output_field(line, real_output_field(max_layer_res, '(ES14.6)'))
    call append_output_field(line, real_output_field(max_layer_res_picard, '(ES14.6)'))
    call append_output_field(line, real_output_field(max_dpsi_raw, '(ES14.6)'))
    call append_output_field(line, real_output_field(max_dpsi_used, '(ES14.6)'))
    write(unit, '(A)') trim(line)
end subroutine print_solver_trace

subroutine print_failure_tracker(date, hr, step, dt_hr, i, cell, diff_h, diff_p, total_residual, &
                               & total_residual_picard, min_h_margin, min_h_margin_layer, h_converg)
    character(len=10), intent(in) :: date
    integer, intent(in) :: hr, step, i, cell, min_h_margin_layer
    real(rk), intent(in) :: dt_hr
    real(rk), intent(in) :: diff_h(:), diff_p, total_residual, total_residual_picard
    real(rk), intent(in) :: min_h_margin, h_converg
    integer :: unit, max_diff_h_layer
    real(rk) :: report_tol, max_diff_h
    character(len=:), allocatable :: line

    if (.not. any(files%name == 'failure_tracker.txt' .and. files%is_enabled)) return

    unit = get_unit_by_filename('failure_tracker.txt', files)
    report_tol = max(1.e-3_rk, 10._rk * h_converg)

    max_diff_h = maxval(diff_h)
    max_diff_h_layer = findloc(diff_h, max_diff_h, dim=1)

    if (max_diff_h - h_converg > report_tol) then
        if (allocated(line)) deallocate(line)
        call append_output_field(line, text_output_field(date))
        call append_output_field(line, int_output_field(hr))
        call append_output_field(line, int_output_field(step))
        call append_output_field(line, real_output_field(dt_hr, '(F8.4)'))
        call append_output_field(line, int_output_field(i))
        call append_output_field(line, int_output_field(cell))
        call append_output_field(line, int_output_field(max_diff_h_layer))
        call append_output_field(line, text_output_field('diff_h_max'))
        call append_output_field(line, real_output_field(max_diff_h, '(F10.4)'))
        call append_output_field(line, real_output_field(max_diff_h - h_converg, '(F10.4)'))
        write(unit, '(A)') trim(line)
    end if

    if (diff_p - h_converg > report_tol) then
        if (allocated(line)) deallocate(line)
        call append_output_field(line, text_output_field(date))
        call append_output_field(line, int_output_field(hr))
        call append_output_field(line, int_output_field(step))
        call append_output_field(line, real_output_field(dt_hr, '(F8.4)'))
        call append_output_field(line, int_output_field(i))
        call append_output_field(line, int_output_field(cell))
        call append_output_field(line, int_output_field(0))
        call append_output_field(line, text_output_field('diff_p'))
        call append_output_field(line, real_output_field(diff_p, '(F10.4)'))
        call append_output_field(line, real_output_field(diff_p - h_converg, '(F10.4)'))
        write(unit, '(A)') trim(line)
    end if

    if (abs(total_residual) - h_converg > report_tol) then
        if (allocated(line)) deallocate(line)
        call append_output_field(line, text_output_field(date))
        call append_output_field(line, int_output_field(hr))
        call append_output_field(line, int_output_field(step))
        call append_output_field(line, real_output_field(dt_hr, '(F8.4)'))
        call append_output_field(line, int_output_field(i))
        call append_output_field(line, int_output_field(cell))
        call append_output_field(line, int_output_field(0))
        call append_output_field(line, text_output_field('total_balance'))
        call append_output_field(line, real_output_field(abs(total_residual), '(F10.4)'))
        call append_output_field(line, real_output_field(abs(total_residual) - h_converg, '(F10.4)'))
        write(unit, '(A)') trim(line)
    end if

    if (abs(total_residual_picard) - h_converg > report_tol) then
        if (allocated(line)) deallocate(line)
        call append_output_field(line, text_output_field(date))
        call append_output_field(line, int_output_field(hr))
        call append_output_field(line, int_output_field(step))
        call append_output_field(line, real_output_field(dt_hr, '(F8.4)'))
        call append_output_field(line, int_output_field(i))
        call append_output_field(line, int_output_field(cell))
        call append_output_field(line, int_output_field(0))
        call append_output_field(line, text_output_field('total_balance_picard'))
        call append_output_field(line, real_output_field(abs(total_residual_picard), '(F10.4)'))
        call append_output_field(line, real_output_field(abs(total_residual_picard) - h_converg, '(F10.4)'))
        write(unit, '(A)') trim(line)
    end if

    if (-min_h_margin - h_converg > report_tol) then
        if (allocated(line)) deallocate(line)
        call append_output_field(line, text_output_field(date))
        call append_output_field(line, int_output_field(hr))
        call append_output_field(line, int_output_field(step))
        call append_output_field(line, real_output_field(dt_hr, '(F8.4)'))
        call append_output_field(line, int_output_field(i))
        call append_output_field(line, int_output_field(cell))
        call append_output_field(line, int_output_field(min_h_margin_layer))
        call append_output_field(line, text_output_field('below_h_res'))
        call append_output_field(line, real_output_field(-min_h_margin, '(F10.4)'))
        call append_output_field(line, real_output_field(-min_h_margin - h_converg, '(F10.4)'))
        write(unit, '(A)') trim(line)
    end if
end subroutine print_failure_tracker

subroutine prepare_output_files(cell_i)
    type(cell_information), intent(in) :: cell_i(:)
    integer :: i
    print *, ''
    call logi('Preparing output files...')

    ! Sets name, columns names, path and other information for each output file
    call gather_output_info(cell_i, files)

    ! According to simulation options decides which files need to be printed (file%enabled = .true.)
    call apply_output_policy(files, arg%verbose, arg%succint)

    do i = 1, size(files)
        if (.not. files(i)%is_enabled) cycle
        call open_output_file(i)
    end do

    call logi('Output files are ready!')
end subroutine prepare_output_files

! Fills the file() array. Currently hardcoded, but could be read from a database in the future. Todo?
subroutine gather_output_info(cell_i, files_list)
    type(cell_information), intent(in) :: cell_i(:)
    type(output_file), allocatable, intent(out) :: files_list(:)

    integer :: c, j
    character(len=32), allocatable :: cols(:)
    character(len=64) :: name

    allocate(files_list(0))

    ! generic files
    name = 'full_balance.csv'
    cols = [character(len=32) :: 'DoS', 'Date', 'pond height (mm)', 'irrigation (mm)',    &
           &                     'rain (mm)', 'intercept. (mm)', 'runoff (mm)',            &
           &                     'Infiltr. (mm)', 'Evap. (mm)']
        do j = 1, maxval(soil_db(:)%num_layers)
            cols = [character(len=32) :: cols, 'Theta'//itoa(j)//'(m3/m3)']
            cols = [character(len=32) :: cols, 'Wcont.'//itoa(j)//'(mm)']
            cols = [character(len=32) :: cols, 'Phead'//itoa(j)//'(mm)']
            cols = [character(len=32) :: cols, 'Tran.'//itoa(j)//'(mm)']
            cols = [character(len=32) :: cols, 'Perc.'//itoa(j)//'(mm)']
        end do
    if (opts%print_full_balance_file) call append_output_file_info(files_list, name, cols)

    name = 'iterations_log.txt'
    cols = [character(len=32) :: 'Date', 'Hour', 'Substep', 'DtHr', 'Iteration', 'Cell', &
           &                     'Layer', 'h_new', 'h_old', 'h_0', 'h_perc', 'h_t',       &
           &                     'h_e', 'h_inf_pond', 'h_rain'                            ]
    call append_output_file_info(files_list, name, cols, is_debug=.true.)

    name = 'failure_tracker.txt'
    cols = [character(len=32) :: 'Date', 'Hour', 'Substep', 'DtHr', 'Iteration', &
           &                     'Cell', 'Layer', 'Reason', 'diff', 'exceedance'  ]
    call append_output_file_info(files_list, name, cols, is_debug=.true.)

    name = 'solver_trace.txt'
    cols = [character(len=32) :: 'Date', 'Hour', 'Substep', 'DtHr', 'Iteration', 'Cell',        &
           &                     'LineSearchIter', 'UsedFallback', 'Omega', 'OldResNorm',        &
           &                     'SelectedResNorm', 'BestResNorm', 'ResidualRatio', 'DiffHMax',  &
           &                     'DiffP', 'DiffB', 'MaxLayerRes', 'MaxLayerResPicard',           &
           &                     'MaxDPsiRaw', 'MaxDPsiUsed'                                      ]
    call append_output_file_info(files_list, name, cols, is_debug=.true.)

    name = 'balance_diag.txt'
    cols = [character(len=32) :: 'Date', 'Hour', 'Substep', 'DtHr', 'Iteration', 'Cell', &
           &                     'Layer', 'dStorage', 'dStoragePicard', 'FaceIn',        &
           &                     'FaceOut', 'Sink', 'LayerResidual',                      &
           &                     'LayerResidualPicard', 'SoilChange', 'SoilChangePicard',&
           &                     'PondChange', 'SurfaceIn', 'PondEvap', 'SoilEvap',      &
           &                     'BottomFlux', 'TotalResidual', 'TotalResidualPicard'    ]
    call append_output_file_info(files_list, name, cols, is_debug=.true.)

    name = 'substep_bottom_diag.txt'
    cols = [character(len=32) :: 'Date', 'Hour', 'Substep', 'DtHr', 'Iteration', 'Cell', &
           &                     'Layer', 'UseHeadBottom', 'h', 'psi', 'Theta', 'Kr',    &
           &                     'Ksat', 'Qbot', 'QbotFreeDrainage'                       ]
    call append_output_file_info(files_list, name, cols, is_debug=.true.)

    name = 'hourly_storage_diag.txt'
    cols = [character(len=32) :: 'Date', 'Hour', 'HrFracs', 'Cell', 'Layer', 'psi',          &
           &                     'Theta', 'CThetaAnalytic', 'CThetaFD',                       &
           &                     'CThetaSolver', 'StorageSlope', 'NetLayerIn'                 ]
    call append_output_file_info(files_list, name, cols, is_debug=.true.)

    ! control-cells files
    do c = 1, opts%tot_cells

        if (is_control_cell(c)) then

            name = ('pheno_' // itoa(c) // '.csv')
            cols = [character(len=32) :: 'DoS', 'date', 'ET0 (mm)', 'is_growing', 'crop id', 'GDD', 'height (m)', &
                &                     'LAI', 'kcb', 'root_z', 'cn_pheno'                                       ]
            call append_output_file_info(files_list, name, cols)

            name = ('moisture_' // itoa(c) // '.csv')
            cols = [character(len=32) :: 'DoS', 'Date']
            do j = 1, soil_db(cell_i(c)%soil_id)%num_layers
                cols = [character(len=32) :: cols, 'h_lyr'//itoa(j)//'(mm)']
            end do
            call append_output_file_info(files_list, name, cols)

        end if

        name = ('balance_' // itoa(c) // '.csv')
        cols = [character(len=32) :: 'DoS', 'Date', 'pond height (mm)', 'irrigation (mm)',    &
            &                     'rain (mm)', 'intercept. (mm)', 'runoff (mm)',              &
            &                     'Infiltr. (mm)', 'Evap. (mm)']
        do j = 1, soil_db(cell_i(c)%soil_id)%num_layers
            cols = [character(len=32) :: cols, 'Theta'//itoa(j)//'(m3/m3)']
            cols = [character(len=32) :: cols, 'Wcont.'//itoa(j)//'(mm)']
            cols = [character(len=32) :: cols, 'Phead'//itoa(j)//'(mm)']
            cols = [character(len=32) :: cols, 'Tran.'//itoa(j)//'(mm)']
            cols = [character(len=32) :: cols, 'Perc.'//itoa(j)//'(mm)']
        end do
        if (is_control_cell(c) .and. trim(opts%print_cell_balance_files) /= "none") then
            call append_output_file_info(files_list, name, cols, is_essential=.true.)
        else if (trim(opts%print_cell_balance_files) == 'all') then
            call append_output_file_info(files_list, name, cols)
        end if

    end do
end subroutine gather_output_info

subroutine append_output_file_info(files_list, name, columns, is_essential, is_debug)
    type(output_file), allocatable, intent(inout) :: files_list(:)
    character(len=*), intent(in) :: name
    character(len=*), intent(in) :: columns(:)
    logical, intent(in), optional :: is_essential, is_debug

    type(output_file), allocatable :: tmp(:) ! todo: will this not work without using tmp?
    integer :: n

    n = size(files_list)
    allocate(tmp(n+1))
    if (n>0) tmp(1:n) = files_list

    tmp(n+1)%name         = name
    tmp(n+1)%col_names    = columns
    tmp(n+1)%is_essential = check_optional_flag(is_essential)
    tmp(n+1)%is_debug     = check_optional_flag(is_debug)

    tmp(n+1)%path         = trim(paths%out_fold)//trim(name)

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
    character(len=512) :: columns_string, iomsg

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
    columns_string = trim(files(i)%col_names(1))
    do j = 2, size(files(i)%col_names)
        columns_string = trim(columns_string)//opts%separator//files(i)%col_names(j)
    end do
    write(unit, '(A)') trim(columns_string)
end subroutine open_output_file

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

subroutine write_balance(dos, date, soil, weather, h_irr_day, s_id)
    integer, intent(in) :: dos, s_id(:)
    character(len=10), intent(in) :: date
    type(weather_time_series), intent(in) :: weather
    type(soil_status), intent(in) :: soil(:)
    real(rk), intent(in) :: h_irr_day(:)

    integer :: cell, lyr_n
    character(len=32), allocatable :: val(:)
    do cell = 1, opts%tot_cells

        val = [character(len=32) ::]
        val = add_to_array(val, dos)                                      ! day of simulation
        val = add_to_array(val, date)                                     ! date
        val = add_to_array(val, soil(cell)%h_pond)                        ! pond height
        val = add_to_array(val, h_irr_day(cell))                          ! irrigation
        val = add_to_array(val, weather%h_rain(dos, cell))                ! rain
        val = add_to_array(val, soil(cell)%h_intercept)                   ! canopy interception
        val = add_to_array(val, soil(cell)%h_runoff)                      ! runoff
        val = add_to_array(val, sum(soil(cell)%h_inf_24))                 ! infiltration (into first layer)
        val = add_to_array(val, sum(soil(cell)%h_e_24))                   ! evaporation (soil + pond)

        do lyr_n = 1, size(soil(cell)%lyr)
            val = add_to_array(val, &
                & soil(cell)%lyr(lyr_n)%h / soil_db(s_id(cell))%thickness(lyr_n)) ! volumetric water content in layer
            val = add_to_array(val, soil(cell)%lyr(lyr_n)%h)              ! water content in layer
            val = add_to_array(val, soil(cell)%lyr(lyr_n)%psi)            ! pressure head in layer
            val = add_to_array(val, sum(soil(cell)%lyr(lyr_n)%h_t_24))    ! transpiration from layer
            val = add_to_array(val, sum(soil(cell)%lyr(lyr_n)%h_perc_24)) ! percolation from layer
        end do
        if (is_output_enabled('full_balance.csv', files)) call write_row('full_balance.csv', val)
        if (is_output_enabled('balance_'//itoa(cell)//'.csv', files)) then
            call write_row('balance_'//itoa(cell)//'.csv', val) ! cell-specific file
        end if
    end do
end subroutine write_balance

subroutine write_control_cell_pheno(dos, date, crop_ts, et0_day)
    integer, intent(in) :: dos
    character(len=10), intent(in) :: date
    type(crop_time_series), intent(in) :: crop_ts
    real(rk), intent(in) :: et0_day(:)
    integer :: cell, i
    character(len=32), allocatable :: val(:)
    do i = 1, size(opts%control_cells)
        cell = opts%control_cells(i)
        val = [character(len=32) ::]
        val = add_to_array(val, dos)                           ! day of simulation
        val = add_to_array(val, date)                          ! date
        val = add_to_array(val, et0_day(cell))                 ! daily reference ET
        val = add_to_array(val, crop_ts%is_growing(dos, cell)) ! is the crop growing?
        val = add_to_array(val, crop_ts%id(dos, cell))         ! crop id
        val = add_to_array(val, crop_ts%gdd(dos, cell))        ! growing degree days
        val = add_to_array(val, crop_ts%height(dos, cell))     ! crop height
        val = add_to_array(val, crop_ts%lai(dos, cell))        ! leaf area index
        val = add_to_array(val, crop_ts%kc_b(dos, cell))       ! basal crop coefficient
        val = add_to_array(val, crop_ts%root_z(dos, cell))     ! root depth
        val = add_to_array(val, crop_ts%cn_pheno(dos, cell))   ! cn pheno

        if (is_output_enabled('pheno_'//itoa(cell)//'.csv', files)) then
            call write_row('pheno_'//itoa(cell)//'.csv', val)
        end if
    end do
end subroutine write_control_cell_pheno

subroutine write_control_cell_moisture(dos, date, soil)
    integer, intent(in) :: dos
    character(len=10), intent(in) :: date
    type(soil_status), intent(in) :: soil(:)
    integer :: cell, lyr_n, i
    character(len=32), allocatable :: val(:)
    do i = 1, size(opts%control_cells)
        cell = opts%control_cells(i)
        val = [character(len=32) ::]
        val = add_to_array(val, dos)                          ! day of simulation
        val = add_to_array(val, date)                         ! date

        do lyr_n = 1, size(soil(cell)%lyr)
            val = add_to_array(val, soil(cell)%lyr(lyr_n)%h) ! water content in layer
        end do

        if (is_output_enabled('moisture_'//itoa(cell)//'.csv', files)) then
            call write_row('moisture_'//itoa(cell)//'.csv', val)
        end if
    end do
end subroutine write_control_cell_moisture

subroutine write_row(file_name, row_parts)
    character(len=*), intent(in) :: file_name
    character(len=*), intent(in) :: row_parts(:)
    integer :: unit, i, ios

    if (.not. is_output_enabled(file_name, files)) return

    unit = get_unit_by_filename(file_name, files)
    do i = 1, size(row_parts)
        if (i == 1) then
            write(unit, '(A)', advance='no', iostat=ios) trim(row_parts(i))
        else
            write(unit, '(A)', advance='no', iostat=ios) opts%separator//trim(row_parts(i))
        end if
    end do
    if (ios /= 0) then
        call loge('Could not write row in out file "' // &
                & files(findloc(files%unit, unit, dim=1))%name // &
                & '" (ios /= 0).')
    end if
    write(unit, *) ! Newline at the end (needed because other write statements have advance='no')
end subroutine write_row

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

subroutine close_output_files()
    integer :: i
    do i = 1, size(files)
        if (files(i)%is_enabled .and. files(i)%unit > 0) close(files(i)%unit)
    end do
end subroutine close_output_files

end module mod_output
