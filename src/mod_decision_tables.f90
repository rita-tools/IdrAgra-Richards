module mod_decision_tables
use mod_utility, only: rk, pause_and_stop, split_string, solve_simple_math, no_value, parse_input_line, split_txt_columns, &
                     & clean_whitespace, resize_1d_array, move_back_one_line, lower_case, parse_sign_and_value
use mod_databases, only: soil_db, crop_db
implicit none
private
public :: import_decision_tables, consult_decision_table

type keyword
    character(len=32) :: name = ""
    real(rk)          :: value = 0._rk
    logical           :: static = .false. ! todo: If .true., the value isn't recalculated every time the decision table is consulted.
end type keyword

type condition
    character(len=2) :: sign    !  < <= >= > = /=   todo: a "L" sign might be used for logical checks (how would that work? Is it ever needed? Maybe just use =1 or /= 0 since arguments are converted to rk)
    character(len=128) :: value ! either a single value (var) or an expression (var1+var2/var3-var2). Currently only single-operator expressions are supported. todo: implement an expression parser.
    logical :: is_satisfied     ! .true. when the condition is satisfied
end type condition

type outcome
    logical :: perform_action = .false. ! Becomes .true. when all conditions in a row are satisfied. table%cond(any,all,all)%is_satisfied
    real :: amount = 0                  ! Pertains to those tables that have an "amount" column.
end type outcome

type decision_table
    character(len=32) :: name = ""              ! Name of the decision table
    type(keyword), allocatable :: kwords(:)     ! List of all the keywords used in the table (e.g. sowdatemin, fc1)
    type(condition), allocatable :: cond(:,:,:) ! List of all the conditions in the table. Ordered as (row, column, "AND"), skipping "decision" and "amount" columns
    type(outcome) :: out                        ! Boolean and numeric decision. Could be expanded.
    logical :: returns_amount = .false.         ! .true. if the decision table has an "amount" column (e.g. irrigation amount)
    character(len=32), allocatable :: amounts(:)! Lists the decision amounts for each row, if the table has an "amount" column.
end type decision_table

type(decision_table), allocatable :: dtbls(:) ! accessible at the module level

! NOTE: in the context of decision tables, arguments are always real(rk) values.
! This means that logical and integer arguments must be converted to rk. todo: will there ever be any such arguments?
contains

subroutine import_decision_tables(filename)
    character(len=*), intent(in) :: filename

    integer :: unit, ios, n_tables, table_idx, row_idx, col_idx, n_cols, i, col_skip, n_kwords
    real(rk) :: real_value
    integer, parameter :: max_rows = 1000, max_cols = 20, max_cond_per_arg = 5
    integer, allocatable :: n_entries(:)
    character(len=512) :: line, comment, clean_line
    character(len=128) :: val
    character(len=128), allocatable :: col_names(:), cond_strings(:)
    character(len=32) :: lab
    character(len=32), allocatable :: cond_per_arg(:)
    character(len=32), allocatable :: temp_keywords(:)
    character(len=2) :: sign
    type(decision_table) :: tab

    ! First pass: counts tables
    n_tables = 0
    open(newunit=unit, file=filename, status='old', action='read')
    do
        read(unit, '(A)', iostat=ios) line
        if (ios /= 0) exit

        call clean_whitespace(line)
        if (trim(line) == '') cycle

        if (index(adjustl(line), 'TableName =') == 1) then
            n_tables = n_tables + 1
            call resize_1d_array(n_entries, n_tables)
            n_entries(n_tables) = 0
        else ! only if n_tables > 0 todo: consider adding this check
            n_entries(n_tables) = n_entries(n_tables) + 1
            if (n_entries(n_tables) > max_rows) then
                print *, "Error - Decision table", n_tables, "has more rows than the maximum allowed (", max_rows, ")."
                print *, "       Please increase max_rows in mod_decision_tables.f90 and recompile."
                call pause_and_stop()
            end if
        end if
    end do

    if (n_tables == 0) then
        print *, "Warning - no decision tables found in file", trim(filename)
        return
    end if

    allocate(dtbls(n_tables))

    ! Second pass: reads tables and fills dtbls(:) array
    rewind(unit)

    table_idx = 0
    do
        read(unit, '(A)', iostat=ios) line
        if (ios /= 0 .or. index(line, '#######') > 0) exit
        if (trim(line) == '') cycle

        if (index(line, 'TableName') > 0) then
            call parse_input_line(line, lab, val, comment)
            dtbls(table_idx)%name = trim(val)
            table_idx = table_idx + 1

            ! Read header (columns)
            read(unit, '(A)', iostat=ios) line
            call split_txt_columns(trim(line), col_names)
            n_cols = size(col_names)
            if (any(lower_case(col_names) == 'amount')) then
                dtbls(table_idx)%returns_amount = .true.
                allocate(dtbls(table_idx)%cond(n_entries(table_idx), n_cols-2, max_cond_per_arg))
            else
                dtbls(table_idx)%returns_amount = .false.
                allocate(dtbls(table_idx)%cond(n_entries(table_idx), n_cols-1, max_cond_per_arg))
            end if

            ! Read rows
            row_idx = 0
            do
                read(unit, '(A)', iostat=ios) line
                if (ios /= 0) exit
                clean_line = line
                call clean_whitespace(clean_line)
                if (trim(clean_line) == '') cycle ! allows blank lines within the table
                if (index(line, 'TableName') > 0) then ! Found a table header --> exits this loop to start reading the next table
                    call move_back_one_line(unit)
                    exit
                end if
                row_idx = row_idx + 1
                call split_txt_columns(trim(line), cond_strings)
                if (size(cond_strings) /= n_cols) then
                    print *, "Error - Inconsistent number of columns in decision table", trim(dtbls(table_idx)%name)
                    print *, "        Expected", n_cols, "but found", size(cond_strings), "in row", row_idx
                    call pause_and_stop()
                end if

                col_skip = 1
                do col_idx = 2, n_cols ! skips column 1, which is the "Decision" column

                    if (dtbls(table_idx)%returns_amount .and. col_idx == 2) then
                        dtbls(table_idx)%amounts(row_idx) = trim(cond_strings(col_idx))
                        col_skip = 2
                        cycle
                    end if

                    ! Splits conditions within the same cell (separated by either "AND" or "&")
                    do i = 1, max_cond_per_arg-1
                        if (index(trim(cond_strings(i)), 'AND') > 0 .or. index(trim(cond_strings(i)), '&') > 0) then
                            call resize_1d_array(cond_per_arg, i+1)
                            if (index(trim(cond_strings(i)), 'AND') > 0) then
                                call split_string(cond_strings(i), 'AND', cond_per_arg(i), cond_per_arg(i+1))
                            else
                                call split_string(cond_strings(i), '&', cond_per_arg(i), cond_per_arg(i+1))
                            end if
                        else
                            exit
                        end if
                    end do

                    ! Divide each condition into sign and value
                    do i = 1, size(cond_per_arg)
                        call parse_sign_and_value(trim(cond_per_arg(i)), sign, val)
                        dtbls(table_idx)%cond(row_idx, col_idx-col_skip, i)%sign = trim(sign)
                        dtbls(table_idx)%cond(row_idx, col_idx-col_skip, i)%value = trim(val)
                    end do
                end do
            end do
        end if
    end do
    close(unit)

    ! Interprets keywords used in each table, allocating the kwords array
    ! Collects unique keywords used in each table and allocates the kwords array
do table_idx = 1, n_tables
    tab = dtbls(table_idx)
    n_kwords = 0
    allocate(temp_keywords(0))

    do row_idx = 1, size(tab%cond, dim=1)
        do col_idx = 1, size(tab%cond, dim=2)
            do i = 1, size(tab%cond, dim=3)
                ! Check if cond(row_idx, col_idx, i)%value is a keyword (not a number)
                read(tab%cond(row_idx, col_idx, i)%value, *, iostat=ios) real_value
                if (ios == 0) cycle ! It's a number, skip

                ! Check if keyword is already in temp_keywords
                if (.not. any(trim(tab%cond(row_idx, col_idx, i)%value) == temp_keywords(:))) then
                    call resize_1d_array(temp_keywords, n_kwords+1)
                    temp_keywords(n_kwords+1) = trim(tab%cond(row_idx, col_idx, i)%value)
                    n_kwords = n_kwords + 1
                end if
            end do
        end do
    end do

    ! Allocate and fill tab%kwords with unique keywords
    if (n_kwords > 0) then
        allocate(tab%kwords(n_kwords))
        tab%kwords(:)%name = temp_keywords(:)
    else
        allocate(tab%kwords(0))
    end if

    dtbls(table_idx)%kwords = tab%kwords
    deallocate(temp_keywords, tab%kwords)
end do
end subroutine import_decision_tables

subroutine consult_decision_table(name, arguments, decision_bool, decision_amount, c_id, s_id)
    character(len=*), intent(in) :: name
    real(rk), intent(in) :: arguments(:)
    integer, optional, intent(in) :: s_id              ! Soil id (might be needed for some decisions, e.g. looking up the vol. water content at field capacity)
    integer, optional, intent(in) :: c_id              ! Crop id (might be needed for some decisions, e.g. looking up crop parameters))
    logical, intent(out) :: decision_bool              ! yes/no decision - always returned
    real(rk), optional, intent(out) :: decision_amount ! numeric decision - optional for certain decisions (e.g. if irrigate == .true., decide irrigation amount)

    type(decision_table) :: table
    integer :: t, i, j, k
    table%out%perform_action = .false.
    table%out%amount = 0._rk

    ! look for decision table with name "name" in dtbls(:) array
    t = findloc(dtbls%name, name, dim=1)
    if (t == 0) then
        print *, "Error - Decision table named ", trim(name), " not found. Is it present in the decision tables file?"
        call pause_and_stop()
    end if
    table = dtbls(t)

    ! Interprets all the keywords used in the decision table, assigning them numerical values. 
    ! NOTE: keywords are not to be confused with table's arguments (i.e. columns).
    call keywords_to_real_values(table%kwords(:)%name, s_id, c_id, table%kwords(:)%value)

    ! Compares arguments with conditions indicated on the table; performs the action when a set of condition is satisfied
    ! NOTE: conditions must be the same size and order as the arguments (which are hard-coded --> table structure is fixed)
    !                                                                   Todo: eventually decide if this is acceptable or more flexibility is needed.
    do i = 1, size(table%cond, dim=1)

        do j = 1, size(table%cond, dim=2)
            ! "-" is the "don't care" symbol --> skips the condition and goes to next argument
            if (table%cond(i,j,1)%sign == '-') then
                table%cond(i,j,1)%is_satisfied = .true.
                cycle
            end if

            do k = 1, size(table%cond, dim=3)
                call compare_condition(arguments(j), table%kwords(:)%name, table%kwords(:)%value, table%cond(i,j,k))
            end do
        end do

        if (all(table%cond(i,:,:)%is_satisfied)) then
            table%out%perform_action = .true.
            print *, "Decided to perform action ", name
            if (present(decision_amount)) then
                ! If the decision table has an "amount" column, assign the value to decision_amount
                ! table%out%amount = ...
                table%out%amount = no_value
                print *, "Decision amount:", table%out%amount
            end if
            exit ! exits the loop early after deciding to perform the action
        end if

    end do

    decision_bool = table%out%perform_action
    if (present(decision_amount)) decision_amount = table%out%amount
end subroutine consult_decision_table

! Compares the value of "argument" (a column of the decision table) against "cond%value" (usually some kind of threshold)
! ("cond%value" can be either a numerical value or a keyword whose value needs to be looked up. It can also be a simple expression, e.g. kword1+30).
subroutine compare_condition(argument, kwords_names, kwords_values, cond)
    real(rk), intent(in) :: argument
    character(len=32), intent(in) :: kwords_names(:)
    real(rk), intent(in) :: kwords_values(:)
    type(condition), intent(inout) :: cond

    real(rk) :: num_value

    ! Interprets "cond%value" (string) and returns a numeric value (rk)
    call parse_condition_string(cond%value, kwords_names, kwords_values, num_value)

    ! Compares the numeric value with the argument according to cond%sign
    select case (trim(cond%sign))
        case('<', '<<')
            cond%is_satisfied = (argument <  num_value)
        case('<=')
            cond%is_satisfied = (argument <= num_value)
        case('>', '>>')
            cond%is_satisfied = (argument >  num_value)
        case('>=')
            cond%is_satisfied = (argument >= num_value)
        case('=', '==')
            cond%is_satisfied = (argument == num_value)
        case('/=', '!=', '=/=', '<>')
            cond%is_satisfied = (argument /= num_value)
        case default
            print *, "Error - Unknown sign in condition:", trim(cond%sign), "when interpreting decision table."
            call pause_and_stop()
    end select

end subroutine compare_condition

subroutine parse_condition_string(string, kwords_names, kwords_values, num_value)
    character(len=*), intent(in) :: string
    character(len=32), intent(in) :: kwords_names(:)
    real(rk), intent(in) :: kwords_values(:)
    real(rk), intent(out) :: num_value

    integer :: split, i, kword_idx, ios
    character(len=128) :: expr
    character(len=1) :: operator
    character(len=64), allocatable :: part(:)
    real(rk), allocatable :: val(:)

    ! By default, assumes that the string is a single value
    allocate(part(1), val(1))
    part(1) = string

    ! Checks if the string contains operators (+, -, *, /, ^)
    split = max(index(string, '+'), index(string, '-'), index(string, '*'), index(string, '/'), index(string, '^'))

    if (split > 0) then ! We're dealing with an expression
        expr = string
        operator = string(split:split)
        allocate(part(2), val(2))
        call split_string(expr, operator, part(1), part(2))
    end if

    do i = 1, size(part)
        ! Tries to read the part as a number
        read(part(i), *, iostat=ios) num_value

        ! If it can't be read as a number, its either a keyword or a mistyped value
        if (ios /= 0) then
            ! Tries to find the keyword in the list of keywords
            kword_idx = find_key(kwords_names, trim(part(i)))
            if (kword_idx > 0) then
                val(i) = kwords_values(kword_idx)
            else
                print *, "Error - Unable to parse string:", trim(part(i)), "as a numeric value or keyword."
                call pause_and_stop()
            end if
        end if
    end do

    if (size(part) == 1) then
        num_value = val(1)
    else if (size(part) == 2) then
        num_value = solve_simple_math(val(1), operator, val(2))
    end if
end subroutine parse_condition_string

integer function find_key(keys, search_key)
    character(len=*), intent(in) :: keys(:)
    character(len=*), intent(in) :: search_key
    integer :: i
    find_key = 0
    do i = 1, size(keys)
        if (trim(keys(i)) == trim(search_key)) then
            find_key = i
            return
        end if
    end do
end function find_key

subroutine keywords_to_real_values(keywords, s_id, c_id, values)
    character(len=32), intent(in) :: keywords(:)
    integer, intent(in) :: s_id, c_id
    real(rk), intent(out) :: values(:)

    integer :: i

    do i = 1, size(keywords)
        select case (trim(keywords(i)))
            case('h_fc1')
                values(i) = soil_db(s_id)%t_fc(1) * soil_db(s_id)%thickness(1)
            case('h_sat1')
                values(i) = soil_db(s_id)%t_sat(1) * soil_db(s_id)%thickness(1)
            case('sowdatemin')
                values(i) = crop_db(c_id)%sow_date_min
            case('sowdelaymax')
                values(i) = crop_db(c_id)%sow_delay_max
            case('harvdatemax')
                values(i) = crop_db(c_id)%harv_date_max
            case('gddmaturity')
                values(i) = maxval(crop_db(c_id)%gdd_prog(:))
            case default
                print *, "Error - Couldn't assign a value to keyword", trim(keywords(i)), "when interpreting decision table."
                print *, "        Doublecheck that the keyword is spelled correctly."
                print *, "        If you whish to add a new keyword, look for this error message in the code;"
                print *, "        there, add a new case for your keyword following the commented-out preset (just below)."
                call pause_and_stop()
!           case('yourkeyword') note: lowercase is required
!               values(i) = keyword_value(within)%the_code (note that it might be necessary to pass additional arguments to this subroutine)
        end select
    end do
end subroutine keywords_to_real_values

end module mod_decision_tables