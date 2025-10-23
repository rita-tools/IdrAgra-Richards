module mod_output
use mod_technical, only: VERSION
use mod_soil, only: soil_status
use mod_cell, only: cell_information
use mod_settings, only: opts, paths, arg, is_control_cell
use mod_weather, only: weather_time_series
use mod_databases, only: soil_db, land_db
use mod_utility, only: rk, itop, ftop, check_optional_flag, itoa, ftoa, btoa, no_value_i
use mod_crop, only: crop_time_series
use mod_logger, only: loge, logw, logi
implicit none
private
public :: print_final_condition, print_iterations_log, prepare_output_files, write_control_cell_balance, &
        & write_control_cell_pheno, write_control_cell_moisture, close_output_files

type output_file
    integer :: unit
    character(len=150) :: path
    character(len=32) :: name
    logical :: is_debug = .false.                  ! if .true., the file is only generated in verbose mode
    logical :: is_essential = .false.              ! if .true., the file is generated even in succint mode
    logical :: is_legacy = .false.                 ! if .true., the file is only generated if opts%print_legacy_files
    logical :: is_enabled                             ! Whether or not the file will be generated. Depends on the flags above.
    character(len=32), allocatable :: col_names(:) ! names of the columns in the file (used to print headers)
end type
type(output_file), allocatable :: files(:) ! accessible throughout the module

integer, allocatable :: reserved_layers(:) ! number of layers to reserve columns for in ouput files for each control cell

contains

subroutine print_iterations_log(i, h_new, h_old, h_og, h_perc, h_t, h_e, h_inf_pond, h_rain, date)
    character(len=10) :: date
    integer :: i, unit
    real(rk) :: h_new, h_old, h_og, h_perc, h_t, h_e, h_inf_pond, h_rain
    unit = get_unit_by_filename('iterations_log.txt', files)
    write(unit, '(A,",",I0,",",F10.4,",",F10.4,",",F10.4,",",F10.4,",",F10.4,",",F10.4,",",F10.4,",",F10.4)') &
         & date, i, h_new, h_old, h_og, h_perc, h_t, h_e, h_inf_pond, h_rain
end subroutine print_iterations_log

subroutine prepare_output_files(cell_i)
    type(cell_information), intent(in) :: cell_i(:)
    integer :: i
    print *, ''
    call logi('Preparing output files...')

    ! Sets name, columns names, path and other information for each output file
    call gather_output_info(cell_i, files)

    ! According to simulation options decides which files need to be printed (file%enabled = .true.)
    call apply_output_policy(files, arg%verbose, arg%succint, opts%legacy_outputs)

    do i = 1, size(files)
        if (.not. files(i)%is_enabled) cycle
        call open_output_file(i)
    end do

    call logi('Output files are ready!')
end subroutine prepare_output_files

! Fills the file(:) and reserved_layers(:) arrays.
subroutine gather_output_info(cell_i, files_list)
    type(cell_information), intent(in) :: cell_i(:)
    type(output_file), allocatable, intent(out) :: files_list(:)

    integer :: i, c, j, n_norm, n
    character(len=:), allocatable :: cols(:), suf
    character(len=64) :: name


    allocate(files_list(0))
    allocate(reserved_layers(opts%tot_cells)) ! todo: should be size(opts%control_cells), but that would require more careful indexing in write_balance() and write_control_cell_moisture()
    reserved_layers(:) = 0

    ! control-cells files
    do i = 1, size(opts%control_cells)
        c = opts%control_cells(i)

        ! Calculates how many layers to reserve columns for in output files
        ! if rice is grown, adds a second set of layers to use during paddy state
        n_norm = soil_db(cell_i(c)%soil_id_normal)%num_layers
        reserved_layers(c) = n_norm
        if (any(land_db(cell_i(c)%landuse_id)%crop_ids == 9)) then
            if (cell_i(c)%soil_id_paddy /= no_value_i) then
                reserved_layers(c) = reserved_layers(c) + soil_db(cell_i(c)%soil_id_paddy)%num_layers
            else
                reserved_layers(c) = reserved_layers(c)*2 + 2 ! extra two layers due to hardpan + possible extra if it splits an existing layer
            end if
        end if

        name = ('pheno_' // itoa(c) // '.csv')
        cols = [character(len=32) :: 'DoS', 'date', 'is_growing', 'crop id', 'GDD', 'height (m)', &
               &                     'LAI', 'kcb', 'root_z', 'cn_pheno'                           ]
        call append_output_file_info(files_list, name, cols)

        name = ('balance_' // itoa(c) // '.csv')
        cols = [character(len=32) :: 'DoS', 'Date', 'pond height (mm)', 'irrigation (mm)',    &
               &                     'rain (mm)', 'runoff (mm)', 'Infiltr. (mm)', 'Evap. (mm)']
        do j = 1, reserved_layers(c)
            if (j > n_norm) then
                suf = '_paddy'
                n = j - n_norm
            else
                suf = ''
                n = j
            end if
            cols = [cols, 'Theta'//itoa(n)//suf//'(m3/m3)']
            cols = [cols, 'Wcont.'//itoa(n)//suf//'(mm)']
            cols = [cols, 'Tran.'//itoa(n)//suf//'(mm)']
            cols = [cols, 'Perc.'//itoa(n)//suf//'(mm)']
        end do
        call append_output_file_info(files_list, name, cols, is_essential=.true.)

        name = ('moisture_' // itoa(c) // '.csv')
        cols = [character(len=32) :: 'DoS', 'Date']
        do j = 1, reserved_layers(c)
            cols = [cols, 'Theta'//itoa(j)//'(m3/m3)']
            cols = [cols, 'h_lyr'//itoa(j)//'(mm)']
        end do
        call append_output_file_info(files_list, name, cols)
    end do

    ! generic files
    name = 'iterations_log.txt'
    cols = [character(len=32) :: 'Date', 'Iteration', 'h_new', 'h_old', 'h_og', 'h_perc', 'h_t', 'h_e', 'h_inf_pond', 'h_rain']
    call append_output_file_info(files_list, name, cols, is_legacy=.true., is_debug=.true.)

end subroutine gather_output_info

subroutine append_output_file_info(files_list, name, columns, is_essential, is_debug, is_legacy)
    type(output_file), allocatable, intent(inout) :: files_list(:)
    character(len=*), intent(in) :: name
    character(len=*), intent(in) :: columns(:)
    logical, intent(in), optional :: is_essential, is_debug, is_legacy

    type(output_file), allocatable :: tmp(:) ! todo: will this not work without using tmp?
    integer :: n

    n = size(files_list)
    allocate(tmp(n+1))
    if (n>0) tmp(1:n) = files_list

    tmp(n+1)%name         = name
    tmp(n+1)%col_names    = columns
    tmp(n+1)%is_essential = check_optional_flag(is_essential)
    tmp(n+1)%is_debug     = check_optional_flag(is_debug)
    tmp(n+1)%is_legacy    = check_optional_flag(is_legacy)

    tmp(n+1)%path         = trim(paths%out_fold)//trim(name)

    call move_alloc(tmp, files_list)
end subroutine

subroutine apply_output_policy(f, verbose, succinct, legacy_mode)
  type(output_file), intent(inout) :: f(:)
  logical, intent(in) :: verbose, succinct, legacy_mode
  integer :: i
  do i = 1, size(f)
    ! base rule: keep essential, drop debug unless verbose, drop non-essential if succinct
    f(i)%is_enabled = (f(i)%is_essential) .or. verbose .or. .not. f(i)%is_debug
    if (succinct .and. .not. f(i)%is_essential) f(i)%is_enabled = .false.
    if (.not. legacy_mode .and. f(i)%is_legacy) f(i)%is_enabled = .false.
  end do
end subroutine apply_output_policy

! Opens the specified output file in "replace" mode; then, writes a comment line and column headers
! The file then stays open until the end of the simulation.
subroutine open_output_file(i)
    integer, intent(in) :: i

    integer :: unit, j
    character(len=256) :: header
    character(len=8)   :: date_ug ! ugly
    character(len=10)  :: time_ug
    character(len=10)  :: date_pr ! pretty
    character(len=5)   :: time_pr
    character(len=512) :: columns_string

    open(newunit=unit, file=files(i)%path, status='replace', action='write')
    files(i)%unit = unit

    ! Writes comment line
    call date_and_time(date_ug, time_ug)
    date_pr = date_ug(1:4)//'-'//date_ug(5:6)//'-'//date_ug(7:8)
    time_pr = time_ug(1:2)//':'//time_ug(3:4)
    header = "Generated on "//date_pr//" at "//time_pr//', within project "'//trim(opts%proj_name)//'", by IdrAgra '//VERSION
    write(unit, *) trim(header)

    ! Writes column headers
    columns_string = trim(files(i)%col_names(1))
    do j = 2, size(files(i)%col_names)
        columns_string = trim(columns_string)//opts%separator//files(i)%col_names(j)
    end do
    write(unit, *) trim(columns_string)
end subroutine open_output_file

! Decides the starting column index for writing layer data in output files,
! so that when the number of layers changes (e.g. due to paddy switching) all layer data is shifted to unoccupied columns.
! todo: eventually, the original columns could be filled with weighted averages of the new layers, instead of just leaving them blank.
pure integer function set_starting_column(is_paddy, n_fixed, n_norm, cols_per_layer) result(start_idx)
  logical, intent(in) :: is_paddy
  integer, intent(in) :: n_fixed, n_norm, cols_per_layer
  if (is_paddy) then
     ! Fixed columns + full normal-layer block; paddy starts here
     start_idx = n_fixed + 1 + cols_per_layer * n_norm
  else
     ! Normal runs immediately after fixed columns
     start_idx = n_fixed + 1
  end if
end function set_starting_column

pure function get_n_lyrs_norm(s_id) result(n_lyrs_norm)
    integer, intent(in) :: s_id
    integer :: n_lyrs_norm, base_id
    ! If we're on a paddy profile, original_id points to the normal one.
    if (soil_db(s_id)%is_paddy .and. soil_db(s_id)%original_id /= no_value_i) then
        base_id = soil_db(s_id)%original_id
    else
        base_id = s_id
    end if
    n_lyrs_norm = soil_db(base_id)%num_layers
end function get_n_lyrs_norm

subroutine write_control_cell_balance(dos, date, soil, weather, h_irr_day, s_id)
    integer, intent(in) :: dos, s_id(:)
    character(len=10), intent(in) :: date
    type(weather_time_series), intent(in) :: weather
    type(soil_status), intent(in) :: soil(:)
    real(rk), intent(in) :: h_irr_day(:)

    integer :: cell, lyr_n, n_fixed_cols, n_res, n_layers, start_col, k, cols_per_layer, i
    logical :: is_paddy
    character(len=32), allocatable :: out(:)

    n_fixed_cols = 8 ! number of columns non-layer-related (this number must match the number of fixed columns written below (Out(1..x)))
    cols_per_layer = 4 ! number of columns per soil layer (this number must match the number of layer-related columns written below (Out(k..k+x)))

    do i = 1, size(opts%control_cells)
        cell = opts%control_cells(i)
        n_res = reserved_layers(cell)
        allocate(out(n_fixed_cols + cols_per_layer*n_res))
        out = ''

        ! fixed fields (1..8)
        out(1) = itoa(dos)                                                                 ! day of simulation
        out(2) = date                                                                      ! date
        out(3) = ftoa(soil(cell)%h_pond)                                                   ! pond height (mm)
        out(4) = ftoa(h_irr_day(cell))                                                     ! irrigation (mm)
        out(5) = ftoa(weather%h_rain(dos, cell))                                           ! rain (mm)
        out(6) = ftoa(soil(cell)%h_runoff)                                                 ! runoff (mm)
        out(7) = ftoa(sum(soil(cell)%h_inf_24))                                            ! infiltration (mm)
        out(8) = ftoa(sum(soil(cell)%h_e_24))                                              ! evaporation (mm)

        n_layers = size(soil(cell)%lyr)
        is_paddy = soil_db(s_id(cell))%is_paddy
        start_col = set_starting_column(is_paddy, n_fixed_cols, get_n_lyrs_norm(s_id(cell)), cols_per_layer)

        ! layer group k = 0..n_cur-1, columns are 4 each
        do lyr_n = 1, n_layers
            k = start_col + cols_per_layer*(lyr_n-1)
            out(k) = ftoa(soil(cell)%lyr(lyr_n)%h_ / soil_db(s_id(cell))%thickness(lyr_n)) ! water content (m3/m3)
            out(k+1) = ftoa(soil(cell)%lyr(lyr_n)%h_)                                      ! water content (mm)
            out(k+2) = ftoa(sum(soil(cell)%lyr(lyr_n)%h_t_24))                             ! transpiration (mm)
            out(k+3) = ftoa(sum(soil(cell)%lyr(lyr_n)%h_perc_24))                          ! percolation (mm)
        end do

        call write_row('balance_'//itoa(cell)//'.csv', out)
        deallocate(out)
    end do
end subroutine write_control_cell_balance

subroutine write_control_cell_pheno(dos, date, crop_ts)
    integer, intent(in) :: dos
    character(len=10), intent(in) :: date
    type(crop_time_series), intent(in) :: crop_ts
    integer :: cell, i
    character(len=32), allocatable :: out(:)
    do i = 1, size(opts%control_cells)
        cell = opts%control_cells(i)

        allocate(out(10)); out = ''
        out(1) = itoa(dos)                           ! day of simulation
        out(2) = date                                ! date
        out(3) = btoa(crop_ts%is_growing(dos, cell)) ! is the crop growing?
        out(4) = itoa(crop_ts%id(dos, cell))         ! crop id
        out(5) = ftoa(crop_ts%gdd(dos, cell))        ! growing degree days
        out(6) = ftoa(crop_ts%height(dos, cell))     ! crop height
        out(7) = ftoa(crop_ts%lai(dos, cell))        ! leaf area index
        out(8) = ftoa(crop_ts%kc_b(dos, cell))       ! basal crop coefficient
        out(9) = ftoa(crop_ts%root_z(dos, cell))     ! root depth
        out(10)= ftoa(crop_ts%cn_pheno(dos, cell))   ! cn pheno

        call write_row('pheno_'//itoa(cell)//'.csv', out)
    end do
end subroutine write_control_cell_pheno

subroutine write_control_cell_moisture(dos, date, soil, s_id)
    integer, intent(in) :: dos, s_id(:)
    character(len=10), intent(in) :: date
    type(soil_status), intent(in) :: soil(:)

    integer :: cell, lyr_n, i, n_fixed_cols, n_res, n_layers, start_col, cols_per_layer, k
    logical :: is_paddy
    character(len=32), allocatable :: out(:)

    n_fixed_cols = 2 ! number of columns non-layer-related (this number must match the number of fixed columns written below (Out(1..x)))
    cols_per_layer = 2 ! number of columns per soil layer (this number must match the number of layer-related columns written below (Out(k..k+x)))

    do i = 1, size(opts%control_cells)
        cell = opts%control_cells(i)
        n_res = reserved_layers(cell)
        allocate(out(n_fixed_cols + n_res*cols_per_layer))
        out = ''

        out(1) = itoa(dos)                                                                 ! day of simulation
        out(2) = date                                                                      ! date

        n_layers = size(soil(cell)%lyr)
        is_paddy = soil_db(s_id(cell))%is_paddy
        start_col = set_starting_column(is_paddy, n_fixed_cols, get_n_lyrs_norm(s_id(cell)), cols_per_layer)

        do lyr_n = 1, n_layers
            k = start_col + cols_per_layer*(lyr_n-1)
            out(k) = ftoa(soil(cell)%lyr(lyr_n)%h_ / soil_db(s_id(cell))%thickness(lyr_n)) ! water content (m3/m3)
            out(k+1) = ftoa(soil(cell)%lyr(lyr_n)%h_)                                      ! water content (mm)
        end do

        call write_row('moisture_'//itoa(cell)//'.csv', out)
        deallocate(out)
    end do
end subroutine write_control_cell_moisture

subroutine write_row(file_name, row_parts)
    character(len=*), intent(in) :: file_name
    character(len=*), intent(in) :: row_parts(:)
    integer :: unit, i, ios
    unit = get_unit_by_filename(file_name, files)
    do i = 1, size(row_parts)
        if (i == 1) then
            write(unit, '(A)', advance='no', iostat=ios) trim(row_parts(i))
        else
            write(unit, '(A)', advance='no', iostat=ios) opts%separator//trim(row_parts(i))
        end if
    end do
    if (ios /= 0) call loge('Could not write row in out file "'//files(findloc(files%unit, unit, dim=1))%name//'" (ios /= 0).')
    write(unit, *) ! Newline at the end (needed because other write statements have advance='no')
end subroutine write_row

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
        if (files(i)%is_enabled) close(files(i)%unit)
    end do
end subroutine close_output_files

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
                print *, "Moisture in layer ", itoa(j), ":", ftop(soil_stat(i)%lyr(j)%h_)
            end do
        end if
    end do
end subroutine print_final_condition

end module mod_output