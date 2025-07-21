module mod_output
use mod_initialization, only: soil_status, cell_information
use mod_settings, only: options, paths, arg
use mod_weather, only: weather_time_series
use mod_databases, only: soil_db
use mod_utility, only: rk, itoa, ftoa, VERSION
implicit none
private
public :: print_final_condition, write_outputs, print_iterations_log, prepare_output_files, write_control_cell_balance

type output_file
    integer :: unit
    character(len=150) :: path
    character(len=32) :: name
    logical :: is_debug = .false.                ! if .true., the file is only generated in verbose mode
    logical :: is_essential = .false.            ! if .true., the file is generated even in succint mode
    character(len=32), allocatable :: columns(:) ! names of the columns in the file (used to print headers)
end type
type(output_file), allocatable :: file(:) ! accessible throughout the module

interface add_to_array
    module procedure add_int_to_array, add_real_to_array, add_string_to_array
end interface

contains

subroutine print_iterations_log(i, h_new, h_old, h_og, h_perc, h_t, h_e, h_inf_pond, h_rain, date)
    character(len=10) :: date
    integer :: i, unit
    real(rk) :: h_new, h_old, h_og, h_perc, h_t, h_e, h_inf_pond, h_rain
    unit = get_unit_by_filename(file, 'iterations_log.txt')
    write(unit, '(A,",",I0,",",F10.4,",",F10.4,",",F10.4,",",F10.4,",",F10.4,",",F10.4,",",F10.4,",",F10.4)') &
         & date, i, h_new, h_old, h_og, h_perc, h_t, h_e, h_inf_pond, h_rain
end subroutine print_iterations_log

subroutine prepare_output_files(cell_i)
    type(cell_information), intent(in) :: cell_i(:)
    integer :: i
    print *, ''
    print *, 'Preparing output files...'
    ! Reads output files information from the database and stores them in 'file' variable
    call read_output_info(cell_i, file)

    ! Opens all files and prints headers; then, deletes unnecessary files
    ! (i.e., debug if not in arg%verbose; non-essential if in arg%succint)
    do i = 1, size(file)
        call open_output_file(i)

        ! Decides whether to keep the file (cycle) or not
        if (arg%verbose) cycle                                    ! keeps all files            (debug mode)     | progressively |
        if (.not. arg%succint .and. .not. file(i)%is_debug) cycle ! keeps only non-debug files (normal mode)    |     more      |
        if (arg%succint .and. file(i)%is_essential) cycle         ! keeps only essential files (succint mode)   v   selective   v

        ! If still in the loop, deletes the file and set its unit to 0 (later used to check if the file is open)
        close(file(i)%unit, status='delete')
        file(i)%unit = 0
    end do
    print *, 'Output files are ready!'
end subroutine prepare_output_files

! Fills the file() variable with column names and file names.
! Currently hardcoded, but could be read from a database in the future. Todo?
subroutine read_output_info(cell_i, f)
    type(cell_information), intent(in) :: cell_i(:)
    type(output_file), allocatable, intent(out) :: f(:)
    integer :: c, n_layers, j, col_idx, i
    character(len=16), allocatable :: columns(:)

    allocate(f(3 + size(options%control_cells))) ! 3 hardcoded files + 1 for each control cell

    ! Single-cell (control cells) outputs
    i = 1
    do c = 1, options%tot_cells
        if (.not. any(options%control_cells(:) == c)) cycle ! skips non-control cells

        n_layers = soil_db(cell_i(c)%soil_id)%num_layers
        allocate(columns(8 + 3*n_layers)) ! 8 hardcoded columns + 3 for each layer
        col_idx = 1

        ! general outputs
        columns(col_idx) = 'DOS';                                    col_idx = col_idx + 1
        columns(col_idx) = 'Date';                                   col_idx = col_idx + 1
        columns(col_idx) = 'Cell';                                   col_idx = col_idx + 1
        columns(col_idx) = 'HPond.(mm)';                             col_idx = col_idx + 1
        columns(col_idx) = 'Irr.(mm)';                               col_idx = col_idx + 1
        columns(col_idx) = 'Rain(mm)';                               col_idx = col_idx + 1
        columns(col_idx) = 'Inf.(mm)';                               col_idx = col_idx + 1 ! or: move to layer 1 only
        columns(col_idx) = 'Evap.(mm)';                              col_idx = col_idx + 1 ! or: move to layer 1 only

        ! layer-dependent outputs
        do j = 1, n_layers
            write(columns(col_idx), '(A,I0,A)') 'Wcont.', j, '(mm)'; col_idx = col_idx + 1
            write(columns(col_idx), '(A,I0,A)') 'Tran.', j, '(mm)';  col_idx = col_idx + 1
            write(columns(col_idx), '(A,I0,A)') 'Perc.', j, '(mm)';  col_idx = col_idx + 1
        end do
        i = findloc(options%control_cells, c, dim=1)
        f(i)%name = 'cell_'//trim(adjustl(itoa(options%control_cells(i))))//'.csv' ! cell_x.csv
        f(i)%columns = columns
        deallocate(columns)
    end do

    ! Other outputs (eventually update/remove)
    i = size(options%control_cells) + 1
    f(i)%name = 'soil_balance.txt'
    f(i)%columns = [character(len=16) :: 'DOS', 'Date', 'Cell', 'Layer', 'Wcont.(mm)', 'Perc.(mm)' &
                    & , 'Tran.(mm)', 'Evap.(mm)', 'Inf.(mm)', 'Irr.(mm)', 'HPond.(mm)', 'Rain(mm)' ]
    i = i + 1
    f(i)%name = 'iterations_log.txt'
    f(i)%is_debug = .true.
    f(i)%columns = [character(len=16) :: 'Date', 'Iteration', 'h_new', 'h_old' &
                    & , 'h_og', 'h_perc', 'h_t', 'h_e', 'h_inf_pond', 'h_rain' ]
    i = i + 1
    f(i)%name = 'lyr_mm.txt'
    f(i)%columns = [character(len=16) :: 't_', 'h_lyr1', 'h_lyr2', 'h_lyr3', 'h_lyr4', 'h_lyr5', 'h_lyr6', 'Date' ]

    ! Sets all filenames
    do i = 1, size(f)
        f(i)%path = trim(paths%out_fold)//f(i)%name
    end do
end subroutine read_output_info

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

    open(newunit=unit, file=file(i)%path, status='replace', action='write')
    file(i)%unit = unit

    ! Writes comment line
    call date_and_time(date_ug, time_ug)
    if (options%eu_date) then
        date_pr = date_ug(7:8)//'/'//date_ug(5:6)//'/'//date_ug(1:4)
    else
        date_pr = date_ug(5:6)//'/'//date_ug(7:8)//'/'//date_ug(1:4)
    end if
    time_pr = time_ug(1:2)//':'//time_ug(3:4)
    header = "Generated on "//date_pr//" at "//time_pr//', within project "'//trim(options%proj_name)//'", by IdrAgra '//VERSION
    write(unit, *) header

    ! Writes column headers todo: find a way to remove trailing spaces
    columns_string = trim(file(i)%columns(1))
    do j = 2, size(file(i)%columns)
        columns_string = trim(columns_string)//options%separator//file(i)%columns(j)
    end do
    write(unit, *) columns_string
end subroutine

subroutine print_final_condition(soil_stat)
    type(soil_status), intent(in) :: soil_stat(:)
    integer :: i, j
    print *, "Printing final condition for control cell(s)..."
    do i = 1, options%tot_cells
        if (any(options%control_cells(:) == i)) then ! only prints condition if cell ID is found within options%control_cells()
            print *, ''
            print *, "Cell", itoa(i)
            print *, "Pond height:", ftoa(soil_stat(i)%h_pond)
            do j = 1, size(soil_stat(i)%lyr)
                print *, "Moisture in layer", trim(itoa(j)), ":", ftoa(soil_stat(i)%lyr(j)%h_)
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

    integer :: i, cell, lyr_n
    character(len=32), allocatable :: val(:)
    do cell = 1, options%tot_cells
        if (.not. any(options%control_cells(:) == cell)) cycle ! only writes balance if cell ID is found within options%control_cells()

        val = [character(len=32) ::]
        val = add_to_array(val, dos)                                ! day of simulation
        val = add_to_array(val, date)                               ! date
        val = add_to_array(val, cell)                               ! cell ID
        val = add_to_array(val, soil(cell)%h_pond)                  ! pond height
        val = add_to_array(val, h_irr_day(cell))                    ! irrigation
        val = add_to_array(val, weather%h_rain(dos, cell))          ! rain
        val = add_to_array(val, sum(soil(cell)%h_inf_24))           ! infiltration (first layer only)
        val = add_to_array(val, sum(soil(cell)%h_e_24))             ! evaporation (first layer only)

        do lyr_n = 1, size(soil(cell)%lyr)
            val = add_to_array(val, soil(cell)%lyr(lyr_n)%h_)             ! water content in layer
            val = add_to_array(val, sum(soil(cell)%lyr(lyr_n)%h_perc_24)) ! percolation from layer
            val = add_to_array(val, sum(soil(cell)%lyr(lyr_n)%h_t_24))    ! transpiration from layer
        end do

        i = findloc(options%control_cells, cell, dim=1) ! units order depends on the control_cells array order (see read_output_info)
        call write_row(file(i)%unit, val)
    end do
end subroutine write_control_cell_balance

subroutine write_row(unit, elements)
    integer, intent(in) :: unit
    character(len=*), intent(in) :: elements(:)
    integer :: j
    do j = 1, size(elements)
        if (j == 1) then
            write(unit, '(A)', advance='no') trim(elements(j))
        else
            write(unit, '(A)', advance='no') options%separator//trim(elements(j))
        end if
    end do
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
    unit = get_unit_by_filename(file, 'soil_balance.txt')

    do i = 1, options%tot_cells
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
    unit = get_unit_by_filename(file, 'lyr_mm.txt')
    write (unit, *) &
         & soil(1)%lyr(1)%h_, soil(1)%lyr(2)%h_, soil(2)%lyr(1)%h_, soil(2)%lyr(2)%h_, &
         & soil(3)%lyr(1)%h_, soil(3)%lyr(2)%h_, date
end subroutine write_outputs

function add_int_to_array(val, x) result(newval)
    character(len=*), allocatable, intent(in) :: val(:)
    integer, intent(in) :: x
    character(len=len(val)), allocatable :: newval(:)
    integer :: n
    n = size(val)
    allocate(newval(n+1))
    if (n > 0) newval(1:n) = val
    write(newval(n+1), '(I0)') x
end function

function add_real_to_array(val, x) result(newval)
    character(len=*), allocatable, intent(in) :: val(:)
    real(rk), intent(in) :: x
    character(len=len(val)), allocatable :: newval(:)
    integer :: n
    n = size(val)
    allocate(newval(n+1))
    if (n > 0) newval(1:n) = val
    write(newval(n+1), '(F10.2)') x
end function

function add_string_to_array(val, x) result(newval)
    character(len=*), allocatable, intent(in) :: val(:)
    character(len=*), intent(in) :: x
    character(len=len(val)), allocatable :: newval(:)
    integer :: n
    n = size(val)
    allocate(newval(n+1))
    if (n > 0) newval(1:n) = val
    newval(n+1) = trim(x)
end function add_string_to_array

function get_unit_by_filename(files_list, name) result(unit)
    type(output_file), intent(in) :: files_list(:)
    character(len=*), intent(in) :: name
    integer :: unit, i
    unit = -1
    do i = 1, size(files_list)
        if (trim(files_list(i)%name) == trim(name)) then
            unit = files_list(i)%unit
            return
        end if
    end do
end function get_unit_by_filename

end module mod_output