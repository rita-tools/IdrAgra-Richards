module mod_decision_tables
use mod_utility, only: rk, pause_and_stop, split_string, solve_simple_math
use mod_databases, only: soil_db, crop_db
implicit none
private
public :: import_decision_tables, consult_decision_tables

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
end type decision_table

type(decision_table), allocatable :: dtbls(:) ! accessible at the module level

! NOTE: in the context of decision tables, arguments are always real(rk) values. 
! Integers and booleans are converted to real(rk) before being passed to the decision table.
! Booleans are converted to 0._rk (false) and 1._rk (true).
! The same conversion is to be applied to the output of the decision table.
contains

subroutine import_decision_tables(filename)
    character(len=*), intent(in) :: filename

    ! Open the decision tables file(s) and read decision tables

    ! Allocate dtbls based on the number of tables found in the file(s)

    ! Populate the dtbls array with the tables' data
end subroutine import_decision_tables

subroutine consult_decision_tables(name, arguments, decision_bool, decision_amount, c_id, s_id)
    character(len=*), intent(in) :: name
    real(rk), dimension(:), intent(in) :: arguments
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
                print *, "Decision amount:", table%out%amount
            end if
            exit ! exits the loop early after deciding to perform the action
        end if

    end do

    decision_bool = table%out%perform_action
    if (present(decision_amount)) decision_amount = table%out%amount
end subroutine consult_decision_tables

! Compares the value of "argument" (a column of the decision table) against "cond%value" (usually some kind of threshold)
! ("cond%value" can be either a numerical value or a keyword whose value needs to be looked up. It can also be a simple expression, e.g. kword1+30).
subroutine compare_condition(argument, kwords_names, kwords_values, cond)
    real(rk), intent(in) :: argument
    character(len=32), dimension(:), intent(in) :: kwords_names
    real(rk), dimension(:), intent(in) :: kwords_values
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
        case('/=', '!=')
            cond%is_satisfied = (argument /= num_value)
        case default
            print *, "Error - Unknown sign in condition:", trim(cond%sign), "when interpreting decision table."
            call pause_and_stop()
    end select

end subroutine compare_condition

subroutine parse_condition_string(string, kwords_names, kwords_values, num_value)
    character(len=*), intent(in) :: string
    character(len=32), dimension(:), intent(in) :: kwords_names
    real(rk), dimension(:), intent(in) :: kwords_values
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