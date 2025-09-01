module mod_decision_tables
use mod_utility, only: rk, pause_and_stop, split_string, solve_simple_math, no_value, parse_input_line, split_txt_columns, &
                     & clean_whitespace, resize_1d_array, move_back_one_line, lower_case, parse_sign_and_value, itoa,      &
                     & trim_array, append_int, upper_case
use mod_databases, only: soil_db, crop_db
implicit none
private
public :: import_decision_tables, consult_decision_table, debug_decision_tables

type keyword
    character(len=32) :: name = ""
    real(rk)          :: value = 0._rk
    logical           :: static = .false. ! todo: If .true., the value isn't recalculated every time the decision table is consulted.
end type keyword

type :: condition
    character(len=2)  :: sign = ''        ! e.g. '>=', '<=', '==', etc.
    character(len=:), allocatable :: value ! deferred-length; allocate on assign
    logical :: is_satisfied = .false.
end type

type :: cond_cell
    type(condition), allocatable :: items(:)   ! 0..N conditions for this cell
    logical :: dontcare = .false.              ! optional flag for '-'
    logical :: is_satisfied
end type

type outcome
    logical :: perform_action = .false. ! Becomes .true. when all conditions in a row are satisfied. table%cond(any,all,all)%is_satisfied
    real :: amount = 0                  ! Pertains to those tables that have an "amount" column.
end type outcome

type decision_table
    character(len=32) :: name = ""              ! Name of the decision table
    type(keyword), allocatable :: kwords(:)     ! List of all the keywords used in the table (e.g. sowdatemin, fc1)
    type(cond_cell), allocatable :: cond(:,:)   ! List of all the conditions in the table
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

    integer :: unit, ios, n_tables, tab_idx, row_idx, col_idx, n_cols, i, n_kwords, split, j, nparts
    integer :: icol_dec, icol_amt, ncond, jmap
    integer, allocatable :: icol_cond(:)
    real(rk) :: real_value
    integer, allocatable :: n_entries(:)
    character(len=512) :: line, comment, clean_line
    character(len=128) :: val
    character(len=128), allocatable :: col_names(:), cond_strings(:), same_arg_conditions(:), part(:)
    character(len=32) :: lab
    character(len=32), allocatable :: temp_keywords(:)
    character(len=2) :: sign
    character(len=1) :: operator
    character(len=:), allocatable :: cell_text
    type(decision_table) :: tab
    logical :: did_split
    integer :: pos_and, pos_amp, piece
    character(len=:), allocatable :: s

    n_tables = 0
    allocate(n_entries(0))

    ! ---------- First pass: count tables & rows ----------
    open(newunit=unit, file=filename, status='old', action='read')
    do
        read(unit, '(A)', iostat=ios) line
        if (ios /= 0 .or. index(line, '#######') > 0) exit

        call clean_whitespace(line)
        if (trim(line) == '') cycle

        if (index(adjustl(line), 'TableName =') == 1) then
            n_tables = n_tables + 1
            call resize_1d_array(n_entries, n_tables)
            n_entries(n_tables) = -1     ! header will bring it to 0
        else
            n_entries(n_tables) = n_entries(n_tables) + 1
        end if
    end do

    if (n_tables == 0) then
        print *, "Warning - no decision tables found in file", trim(filename)
        close(unit)
        return
    end if

    print *, "Found ", n_tables, "decision tables in file", trim(filename)
    allocate(dtbls(n_tables))

    ! ---------- Second pass: parse tables ----------
    rewind(unit)
    tab_idx = 0
    do
        read(unit, '(A)', iostat=ios) line
        if (ios /= 0 .or. index(line, '#######') > 0) exit

        clean_line = line
        call clean_whitespace(clean_line)
        if (trim(clean_line) == '') cycle

        ! New table
        if (index(line, 'TableName') > 0) then
            tab_idx = tab_idx + 1
            call parse_input_line(line, lab, val, comment)
            dtbls(tab_idx)%name = trim(val)

            ! Header
            read(unit, '(A)', iostat=ios) line
            call split_txt_columns(line, col_names)
            n_cols = size(col_names)

            icol_dec = 0; icol_amt = 0
            do i = 1, n_cols
                select case (lower_case(col_names(i)))
                case ('decision'); icol_dec = i
                case ('amount');   icol_amt = i
                end select
            end do
            if (icol_dec == 0) then
                print *, 'Error: header must contain "Decision".'
                call pause_and_stop()
            end if

            if (allocated(icol_cond)) deallocate(icol_cond)
            allocate(icol_cond(0))
            do i = 1, n_cols
                if (i == icol_dec) cycle
                if (icol_amt > 0 .and. i == icol_amt) cycle
                call append_int(icol_cond, i)
            end do
            ncond = size(icol_cond)

            if (icol_amt > 0) then
                dtbls(tab_idx)%returns_amount = .true.
                allocate(dtbls(tab_idx)%amounts(n_entries(tab_idx)))
            else
                dtbls(tab_idx)%returns_amount = .false.
            end if

            allocate(dtbls(tab_idx)%cond(n_entries(tab_idx), ncond))
            row_idx = 0
            cycle
        end if

        ! ---- Row parsing ----
        row_idx = row_idx + 1
        call split_txt_columns(line, cond_strings)

        if (size(cond_strings) /= n_cols) then
            print *, 'Error - Inconsistent number of columns in "', trim(dtbls(tab_idx)%name), '"', &
                     ' row ', row_idx, ': expected ', n_cols, ' found ', size(cond_strings)
            call pause_and_stop()
        end if

        if (dtbls(tab_idx)%returns_amount) then
            dtbls(tab_idx)%amounts(row_idx) = trim(cond_strings(icol_amt))
        end if

        do jmap = 1, ncond
            col_idx = icol_cond(jmap)
            cell_text = trim(cond_strings(col_idx))

            ! Don't care marker (accept '-' or '~')
            if (cell_text == '-' .or. cell_text == '~') then
                dtbls(tab_idx)%cond(row_idx, jmap)%dontcare = .true.
                if (allocated(dtbls(tab_idx)%cond(row_idx, jmap)%items)) &
                    deallocate(dtbls(tab_idx)%cond(row_idx, jmap)%items)
                cycle
            end if

            ! Split "same-arg" conditions on 'AND' or '&' (case-insensitive for AND)
            if (allocated(same_arg_conditions)) deallocate(same_arg_conditions)
            allocate(same_arg_conditions(1))
            same_arg_conditions(1) = cell_text

            do  ! keep splitting until no separators remain
                did_split = .false.
                do piece = 1, size(same_arg_conditions)
                    s = same_arg_conditions(piece)
                    pos_and = index(upper_case(s), ' AND ')
                    pos_amp = index(s, '&')
                    if (pos_and > 0) then
                        call resize_1d_array(same_arg_conditions, size(same_arg_conditions)+1)
                        call split_string(same_arg_conditions(piece), 'AND', &
                                          same_arg_conditions(piece), same_arg_conditions(size(same_arg_conditions)))
                        did_split = .true.; exit
                    elseif (pos_amp > 0) then
                        call resize_1d_array(same_arg_conditions, size(same_arg_conditions)+1)
                        call split_string(same_arg_conditions(piece), '&',   &
                                          same_arg_conditions(piece), same_arg_conditions(size(same_arg_conditions)))
                        did_split = .true.; exit
                    end if
                end do
                if (.not. did_split) exit
            end do

            ! Allocate exactly the number of parts found
            nparts = size(same_arg_conditions)
            if (allocated(dtbls(tab_idx)%cond(row_idx, jmap)%items)) &
                deallocate(dtbls(tab_idx)%cond(row_idx, jmap)%items)
            allocate(dtbls(tab_idx)%cond(row_idx, jmap)%items(nparts))

            do i = 1, nparts
                call parse_sign_and_value(trim(same_arg_conditions(i)), sign, val)
                dtbls(tab_idx)%cond(row_idx, jmap)%items(i)%sign  = trim(sign)
                dtbls(tab_idx)%cond(row_idx, jmap)%items(i)%value = trim(val)   ! deferred-len char OK
            end do

            deallocate(same_arg_conditions)
        end do
    end do
    close(unit)

    ! ---------- Collect unique keywords from all cells ----------
    do tab_idx = 1, n_tables
        tab = dtbls(tab_idx)
        n_kwords = 0
        allocate(temp_keywords(0))

        do row_idx = 1, size(tab%cond, dim=1)
            do col_idx = 1, size(tab%cond, dim=2)
                if (tab%cond(row_idx, col_idx)%dontcare) cycle
                if (.not. allocated(tab%cond(row_idx, col_idx)%items)) cycle

                do i = 1, size(tab%cond(row_idx, col_idx)%items)
                    ! Start with exactly one part = the value
                    if (allocated(part)) deallocate(part)
                    allocate(part(1))
                    part(1) = tab%cond(row_idx, col_idx)%items(i)%value

                    ! Optional: split a simple binary expression into two tokens
                    split = max( index(part(1), '+'), index(part(1), '-'), index(part(1), '*'), &
                                 index(part(1), '/'), index(part(1), '^') )
                    if (split > 0) then
                        operator = part(1)(split:split)
                        call resize_1d_array(part, 2)
                        call split_string(part(1), operator, part(1), part(2))
                    end if

                    do j = 1, size(part)
                        call clean_whitespace(part(j))
                        read(part(j), *, iostat=ios) real_value
                        if (ios == 0) cycle                         ! numeric
                        if (part(j) == '') cycle                    ! empty
                        if (part(j) == '-' .or. part(j) == '~') cycle  ! dontcare text (defensive)

                        if (.not. any(trim(part(j)) == trim_array(temp_keywords))) then
                            call resize_1d_array(temp_keywords, n_kwords+1)
                            temp_keywords(n_kwords+1) = trim(part(j))
                            n_kwords = n_kwords + 1
                        end if
                    end do
                    deallocate(part)
                end do
            end do
        end do

        ! Save keywords to table
        if (allocated(tab%kwords)) deallocate(tab%kwords)
        if (n_kwords > 0) then
            allocate(tab%kwords(n_kwords))
            tab%kwords(:)%name = temp_keywords(:)
        else
            allocate(tab%kwords(0))
        end if

        dtbls(tab_idx)%kwords = tab%kwords
        if (allocated(temp_keywords)) deallocate(temp_keywords)
        if (allocated(tab%kwords))    deallocate(tab%kwords)   ! local copy only
    end do
end subroutine import_decision_tables

subroutine consult_decision_table(name, arguments, cell_n, date, decision_bool, decision_amount, c_id, s_id)
    character(len=*), intent(in) :: name
    real(rk), intent(in) :: arguments(:)
    integer, intent(in) :: cell_n
    character(len=10), intent(in) :: date
    integer, optional, intent(in) :: s_id              ! Soil id (might be needed for some decisions, e.g. looking up the vol. water content at field capacity)
    integer, optional, intent(in) :: c_id              ! Crop id (might be needed for some decisions, e.g. looking up crop parameters))
    logical, intent(out) :: decision_bool              ! yes/no decision - always returned
    real(rk), optional, intent(out) :: decision_amount ! numeric decision - optional for certain decisions (e.g. if irrigate == .true., decide irrigation amount)

    type(decision_table) :: table
    integer :: t, r, c, i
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
    call keywords_to_real_values(table%kwords(:)%name, table%kwords(:)%value, s_id=s_id, c_id=c_id)

    ! Compares arguments with conditions indicated on the table; performs the action when a set of condition is satisfied
    ! NOTE: conditions must be the same size and order as the arguments (which are hard-coded --> table structure is fixed)
    !                                                                   Todo: eventually decide if this is acceptable or more flexibility is needed.
    do r = 1, size(table%cond, dim=1)
        do c = 1, size(table%cond, dim=2)

            if (table%cond(r,c)%dontcare) then
                table%cond(r,c)%is_satisfied = .true.
            else
                do i = 1, size(table%cond(r,c)%items)
                    call compare_condition(arguments(c), table%kwords(:)%name, table%kwords(:)%value, table%cond(r,c)%items(i))
                end do
                if (all(table%cond(r,c)%items(:)%is_satisfied)) table%cond(r,c)%is_satisfied = .true.
            end if

        end do

        if (all(table%cond(r,:)%is_satisfied)) then
            table%out%perform_action = .true.
            print *, date, ' - Decided to perform action "', trim(name), '" in cell', itoa(cell_n)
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
        deallocate(part, val)
        allocate(part(2), val(2))
        call split_string(expr, operator, part(1), part(2))
    end if

    do i = 1, size(part)
        ! Tries to read the part as a number
        read(part(i), *, iostat=ios) num_value

        ! If it can't be read as a number, its either a keyword or a mistyped value
        if (ios /= 0) then
            ! Tries to find the keyword in the list of keywords
            kword_idx = find_key(kwords_names, trim((part(i))))
            if (kword_idx > 0) then
                val(i) = kwords_values(kword_idx)
            else
                print *, 'Error - Unable to parse string "', trim(part(i)), '" as a numeric value or keyword.'
                print *, '        i.e. it appears to be a non-numeric string not present in the keyword list.'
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

function find_key(keys, search_key) result(out_key)
    character(len=*), intent(in) :: keys(:)
    character(len=*), intent(in) :: search_key
    integer :: i, out_key
    out_key = 0
    do i = 1, size(keys)
        if (trim(lower_case(keys(i))) == trim(lower_case(search_key))) then
            out_key = i
            return
        end if
    end do
end function find_key

subroutine keywords_to_real_values(keywords, values, s_id, c_id)
    character(len=32), intent(in) :: keywords(:)
    integer, intent(in), optional :: s_id, c_id
    real(rk), intent(out) :: values(:)

    integer :: i

    do i = 1, size(keywords)
        select case (trim(lower_case(keywords(i))))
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
                print *, "Error - Couldn't assign a value to keyword '", trim(keywords(i)), "' when interpreting decision table."
                print *, "        Doublecheck that the keyword is spelled correctly."
                print *, "        If you whish to add a new keyword, look for this error message in the code;"
                print *, "        there, add a new case for your keyword following the commented-out preset (just below)."
                call pause_and_stop()
!           case('yourkeyword') note: lowercase is required
!               values(i) = keyword_value(within)%the_code (note that it might be necessary to pass additional arguments to this subroutine)
        end select
    end do
end subroutine keywords_to_real_values

subroutine debug_decision_tables(max_rows_to_show)
   ! Print the contents and order of decision tables.
   !
   ! Usage:
   !   call dump_decision_tables(dtbls)             ! all rows
   !   call dump_decision_tables(dtbls, 5)          ! first 5 rows only
   !
   integer, intent(in), optional    :: max_rows_to_show

   integer :: t, r, c, i, nr, nc, ni, rmax
   character(len=128) :: sgn, valstr
   character(len=256) :: amt
   character(len=2048) :: line, piece

   if (.not. allocated(dtbls)) then
      print *, 'dump_decision_tables: dtbls is not allocated.'
      return
   end if
   if (size(dtbls) == 0) then
      print *, 'dump_decision_tables: dtbls has size 0.'
      return
   end if

   print *, '--- Decision tables dump ---'
   print *, 'Count =', size(dtbls)

   do t = 1, size(dtbls)
      print *
      print '(a,i0,a,a)', 'Table [', t, ']  name = "', trim(dtbls(t)%name), '"'
      if (allocated(dtbls(t)%cond)) then
         nr = size(dtbls(t)%cond, 1)
         nc = size(dtbls(t)%cond, 2)
         print '(a,3(i0,a))', '  cond shape: ', nr, ' x ', nc
      else
         nr = 0; nc = 0; ni = 0
         print *, '  cond: <unallocated>'
      end if

      if (dtbls(t)%returns_amount) then
         if (allocated(dtbls(t)%amounts)) then
            print '(a,i0)', '  amounts: size = ', size(dtbls(t)%amounts)
         else
            print *, '  amounts: <unallocated>'
         end if
      end if

      ! Decide how many rows to show
      if (present(max_rows_to_show)) then
         rmax = min(max_rows_to_show, nr)
      else
         rmax = nr
      end if

      ! Print rows
      do r = 1, rmax
         line = '  Row '//trim(adjustl(itoa(r)))//': '
         if (dtbls(t)%returns_amount) then
            if (allocated(dtbls(t)%amounts)) then
               write(amt, '(g0)') dtbls(t)%amounts(r)
               line = trim(line)//'amt='//trim(adjustl(amt))//' | '
            end if
         end if
         print '(a)', trim(line)

         do c = 1, nc
            piece = ''

            ni = size(dtbls(t)%cond(r,c)%items(:))
            do i = 1, ni

               valstr = trim(dtbls(t)%cond(r, c)%items(i)%value)
               if (valstr == '' .or. valstr == '-') cycle
               sgn = trim(dtbls(t)%cond(r, c)%items(i)%sign)
               if (len_trim(piece) > 0) piece = trim(piece)//' & '
               if (sgn /= '') then
                  piece = trim(piece)//' '//trim(sgn)//' '//trim(valstr)
               else
                  piece = trim(piece)//' '//trim(valstr)
               end if
            end do
            if (len_trim(piece) > 0) then
               print '(a,i0,a,a)', '    C', c, ': ', trim(piece)
            else
               print '(a,i0,a)', '    C', c, ': -'
            end if
         end do
      end do

      ! Keywords (if any)
      if (allocated(dtbls(t)%kwords)) then
         print '(a,i0)', '  keywords: ', size(dtbls(t)%kwords)
         if (size(dtbls(t)%kwords) > 0) then
            line = '    '
            do i = 1, size(dtbls(t)%kwords)
               if (i > 1) line = trim(line)//','
               line = trim(line)//' '//trim(dtbls(t)%kwords(i)%name)
            end do
            print '(a)', trim(line)
         end if
      end if
   end do
   print *, '--- end dump ---'
end subroutine debug_decision_tables

end module mod_decision_tables