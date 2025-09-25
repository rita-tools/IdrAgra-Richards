module mod_output
use mod_stray_types, only: soil_status, cell_information
use mod_settings, only: opts, paths, arg, is_control_cell
use mod_weather, only: weather_time_series
use mod_databases, only: soil_db
use mod_utility, only: rk, itop, ftop, VERSION, add_to_array, check_optional_flag, itoa
use mod_crop, only: crop_time_series
implicit none
private
public :: print_final_condition, write_outputs, print_iterations_log, prepare_output_files, write_control_cell_balance, &
        & write_control_cell_pheno, write_control_cell_moisture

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
    print *, 'Preparing output files...'

    ! Sets name, columns names, path and other information for each output file
    call gather_output_info(cell_i, files)

    ! According to simulation options decides which files need to be printed (file%enabled = .true.)
    call apply_output_policy(files, arg%verbose, arg%succint, opts%legacy_outputs)

    do i = 1, size(files)
        if (.not. files(i)%is_enabled) cycle
        call open_output_file(i)
    end do

    print *, 'Output files are ready!'
end subroutine prepare_output_files

! Fills the file() array. Currently hardcoded, but could be read from a database in the future. Todo?
subroutine gather_output_info(cell_i, files_list)
    type(cell_information), intent(in) :: cell_i(:)
    type(output_file), allocatable, intent(out) :: files_list(:)

    integer :: i, c, j
    character(len=:), allocatable :: cols(:)
    character(len=64) :: name

    allocate(files_list(0))

    ! generic files
    name = 'soil_balance.txt'
    cols = [character(len=32) :: 'DoS', 'Date', 'Layer', 'Wcont.(mm)', 'Perc.(mm)', 'Tran.(mm)', &
           &                     'Evap.(mm)', 'Inf.(mm)', 'Irr.(mm)', 'HPond.(mm)', 'Rain(mm)'   ]
    call append_output_file_info(files_list, name, cols, is_legacy=.true., is_essential=.true.)

    name = 'iterations_log.txt'
    cols = [character(len=32) :: 'Date', 'Iteration', 'h_new', 'h_old', 'h_og', 'h_perc', 'h_t', 'h_e', 'h_inf_pond', 'h_rain']
    call append_output_file_info(files_list, name, cols, is_legacy=.true., is_debug=.true.)

    ! control-cells files
    do i = 1, size(opts%control_cells)
        c = opts%control_cells(i)

        name = ('pheno_' // itoa(c) // '.csv')
        cols = [character(len=32) :: 'DoS', 'date', 'is_growing', 'crop id', 'GDD', 'height (m)', &
               &                     'LAI', 'kcb', 'root_z', 'cn_pheno'                           ]
        call append_output_file_info(files_list, name, cols)

        name = ('balance_' // itoa(c) // '.csv')
        cols = [character(len=32) :: 'DoS', 'Date', 'pond height (mm)', 'irrigation (mm)', &
               &                     'rain (mm)', 'Infiltr. (mm)', 'Evap. (mm)'            ]
        do j = 1, soil_db(cell_i(c)%soil_id)%num_layers
            cols = [cols, 'Wcont.'//itoa(j)//'(mm)']
            cols = [cols, 'Tran.'//itoa(j)//'(mm)']
            cols = [cols, 'Perc.'//itoa(j)//'(mm)']
        end do
        call append_output_file_info(files_list, name, cols, is_essential=.true.)

        name = ('soil_moisture' // itoa(c) // '.csv')
        cols = [character(len=32) :: 'DoS', 'Date']
        do j = 1, soil_db(cell_i(c)%soil_id)%num_layers
            cols = [cols, 'h_lyr'//itoa(j)//'(mm)']
        end do
        call append_output_file_info(files_list, name, cols)

    end do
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
    if (.not. legacy_mode .and. f(i)%is_legacy)      f(i)%is_enabled = .false.
  end do
end subroutine apply_output_policy

! Opens the specified output file in "replace" mode; then, writes a comment line and column headers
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
    if (opts%eu_date) then
        date_pr = date_ug(7:8)//'/'//date_ug(5:6)//'/'//date_ug(1:4)
    else
        date_pr = date_ug(5:6)//'/'//date_ug(7:8)//'/'//date_ug(1:4)
    end if
    time_pr = time_ug(1:2)//':'//time_ug(3:4)
    header = "Generated on "//date_pr//" at "//time_pr//', within project "'//trim(opts%proj_name)//'", by IdrAgra '//VERSION
    write(unit, *) trim(header)

    ! Writes column headers
    columns_string = trim(files(i)%col_names(1))
    do j = 2, size(files(i)%col_names)
        columns_string = trim(columns_string)//opts%separator//files(i)%col_names(j)
    end do
    write(unit, *) trim(columns_string)
end subroutine

subroutine print_final_condition(soil_stat)
    type(soil_status), intent(in) :: soil_stat(:)
    integer :: i, j
    print *, "Printing final condition for control cell(s)..."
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

subroutine write_control_cell_balance(dos, date, soil, weather, h_irr_day)
    integer, intent(in) :: dos
    character(len=10), intent(in) :: date
    type(weather_time_series), intent(in) :: weather
    type(soil_status), intent(in) :: soil(:)
    real(rk), intent(in) :: h_irr_day(:)

    integer :: cell, lyr_n
    character(len=32), allocatable :: val(:)
    do cell = 1, opts%tot_cells
        if (.not. any(opts%control_cells(:) == cell)) cycle ! only writes balance if cell ID is found within options%control_cells()

        val = [character(len=32) ::]
        val = add_to_array(val, dos)                                      ! day of simulation
        val = add_to_array(val, date)                                     ! date
        val = add_to_array(val, soil(cell)%h_pond)                        ! pond height
        val = add_to_array(val, h_irr_day(cell))                          ! irrigation
        val = add_to_array(val, weather%h_rain(dos, cell))                ! rain
        val = add_to_array(val, sum(soil(cell)%h_inf_24))                 ! infiltration (into first layer)
        val = add_to_array(val, sum(soil(cell)%h_e_24))                   ! evaporation (from first layer)

        do lyr_n = 1, size(soil(cell)%lyr)
            val = add_to_array(val, soil(cell)%lyr(lyr_n)%h_)             ! water content in layer
            val = add_to_array(val, sum(soil(cell)%lyr(lyr_n)%h_perc_24)) ! percolation from layer
            val = add_to_array(val, sum(soil(cell)%lyr(lyr_n)%h_t_24))    ! transpiration from layer
        end do

        call write_row('balance_'//itoa(cell)//'.csv', val)
    end do
end subroutine write_control_cell_balance

subroutine write_control_cell_pheno(dos, date, crop_ts)
    integer, intent(in) :: dos
    character(len=10), intent(in) :: date
    type(crop_time_series), intent(in) :: crop_ts
    integer :: cell
    character(len=32), allocatable :: val(:)
    do cell = 1, opts%tot_cells
        if (.not. is_control_cell(cell)) cycle ! only writes pheno for control cells todo: move check upstream?
        val = [character(len=32) ::]
        val = add_to_array(val, dos)                           ! day of simulation
        val = add_to_array(val, date)                          ! date
        val = add_to_array(val, crop_ts%is_growing(dos, cell)) ! is the crop growing?
        val = add_to_array(val, crop_ts%id(dos, cell))         ! crop id
        val = add_to_array(val, crop_ts%gdd(dos, cell))        ! growing degree days
        val = add_to_array(val, crop_ts%height(dos, cell))     ! crop height
        val = add_to_array(val, crop_ts%lai(dos, cell))        ! leaf area index
        val = add_to_array(val, crop_ts%kcb(dos, cell))        ! basal crop coefficient
        val = add_to_array(val, crop_ts%root_z(dos, cell))     ! root depth
        val = add_to_array(val, crop_ts%cn_pheno(dos, cell))   ! cn pheno

        call write_row('pheno_'//itoa(cell)//'.csv', val)
    end do
end subroutine write_control_cell_pheno

subroutine write_control_cell_moisture(dos, date, soil)
    integer, intent(in) :: dos
    character(len=10), intent(in) :: date
    type(soil_status), intent(in) :: soil(:)
    integer :: cell, lyr_n
    character(len=32), allocatable :: val(:)
    do cell = 1, opts%tot_cells
        if (.not. is_control_cell(cell)) cycle ! only writes soil moisture for control cells todo: move this check upstream?
        val = [character(len=32) ::]
        val = add_to_array(val, dos)                          ! day of simulation
        val = add_to_array(val, date)                         ! date

        do lyr_n = 1, size(soil(cell)%lyr)
            val = add_to_array(val, soil(cell)%lyr(lyr_n)%h_) ! water content in layer
        end do

        call write_row('soil_moisture'//itoa(cell)//'.csv', val)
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
    if (ios /= 0) print *, 'Error: could not write row in output file "', files(findloc(files%unit, unit))%name, '" (ios /= 0).'
    write(unit, *) ! Newline at the end
end subroutine write_row

! Old procedure used before the file() variable was introduced.
subroutine write_outputs(dos, date, soil, cell, weather, h_irr_day)
    integer, intent(in) :: dos
    character(len=10), intent(in) :: date
    type (weather_time_series), intent(in) :: weather
    type (cell_information), intent(in) :: cell(:)
    type(soil_status), intent(in) :: soil(:)
    real(rk), intent(in) :: h_irr_day(:)
    real(rk) :: h, pond, perc, irr, inf, e, t, rain
    integer :: i, layer, unit
    character(len=128) :: form1, form2

    form1='(I10,1X,A10,1X,I10,1X,I10,1X,F10.2,1X,F10.2,1X,F10.2,1X,F10.2,1X,F10.2,1X,F10.2,1X,F10.2,1X,F10.2)'
    form2='(I10, 1X, A10, 1X, I10, 1X, I10, 1X, F10.2, 1X, F10.2, 1X, F10.2)'
    unit = get_unit_by_filename('soil_balance.txt', files)

    do i = 1, opts%tot_cells
        do layer = 1, soil_db(cell(i)%soil_id)%num_layers

            h = soil(i)%lyr(layer)%h_
            pond = soil(i)%h_pond
            t = sum(soil(i)%lyr(layer)%h_t_24)
            e = sum(soil(i)%h_e_24)
            irr = h_irr_day(i)
            inf = sum(soil(i)%h_inf_24)
            perc = sum(soil(i)%lyr(layer)%h_perc_24)
            rain = weather%h_rain(dos, i)

            if (layer == 1) then
                write (unit, form1) dos, date, i, layer, h, perc, t, e, inf, irr, pond, rain
            else
                write (unit, form2) dos, date, i, layer, h, perc, t
            end if
        end do
    end do
end subroutine write_outputs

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
    print *, 'Error: file '//trim(file_name)//' not found in the output files list!'
    unit = 0
end function get_unit_by_filename

end module mod_output