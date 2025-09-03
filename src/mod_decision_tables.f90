module mod_decision_tables
use mod_utility, only: rk, pause_and_stop, split_string, solve_simple_math, no_value, parse_input_line, split_txt_columns, &
                     & clean_whitespace, resize_1d_array, move_back_one_line, lower_case, parse_sign_and_value, itoa,      &
                     & trim_array, append_int, upper_case, split_into_tokens, append_str, parse_by_quotes
use mod_databases, only: soil_db, crop_db
use mod_settings, only: paths
implicit none
private
public :: import_decision_tables, consult_decision_table, debug_decision_tables, fetch_dtbls_arguments

type keyword
    character(len=32) :: name = ""
    real(rk)          :: value = 0._rk
    logical           :: static = .false. ! todo: If .true., the value isn't recalculated every time the decision table is consulted.
end type keyword

type :: condition
    character(len=2)  :: sign = ''        ! e.g. '>=', '<=', '==', etc.
    character(len=64) :: value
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
    use, intrinsic :: iso_fortran_env, only: int32
    implicit none
    character(len=*), intent(in) :: filename

    integer :: unit, ios, i,n_cols
    integer :: t, n_tables
    character(len=2048) :: line
    character(len=128), allocatable :: tok(:)
    logical :: header_seen

    ! Per-action bookkeeping (first pass)
    character(len=32), allocatable :: actions(:)
    integer,            allocatable :: count_rows(:)
    logical,            allocatable :: uses_amount(:)

    ! Per-action while filling (second pass)
    integer,            allocatable :: next_row(:)

    ! Column indices (fixed header)
    integer :: icol_action, icol_out1, icol_out2, icol_out3
    integer :: icol_first_cond, ncond_cols, c, r, idx

    ! For splitting cells into same-arg conditions
    character(len=64), allocatable :: parts(:)
    character(len=128), allocatable :: cell
    character(len=2) :: sign
    character(len=128) :: val

    ! ---------- First pass: read header, collect unique Actions and row counts ----------
    header_seen = .false.
    allocate(actions(0), count_rows(0), uses_amount(0))

    open(newunit=unit, file=filename, status='old', action='read', iostat=ios)
    if (ios /= 0) then
        print *, 'Error opening ', trim(filename)
        return
    end if

    icol_action = -1
    do
        read(unit, '(A)', iostat=ios) line
        if (ios /= 0) exit
        if (is_comment_or_blank(line)) cycle

        
        if (.not. header_seen) then
            ! Expect the standard header: Action Out1 Out2 Out3 DOY GDD h_pond h_lyr1 h_forecast sim_mode
            allocate(tok(99)) ! Arbitrary size todo: make dynamic
            call split_into_tokens(line, tok, n_cols)
            icol_action = find_col(tok, 'action')
            icol_out1   = find_col(tok, 'out1')
            icol_out2   = find_col(tok, 'out2')
            icol_out3   = find_col(tok, 'out3')
            icol_first_cond = find_col(tok, 'doy')
            if (icol_action /= 1 .or. icol_out1 /= 2 .or. icol_out2 /= 3 .or. icol_out3 /= 4 .or. icol_first_cond /= 5) then
                print *, 'Error: unexpected header order in decision tables.'
                print *, '       Saw:', ( ' '//trim(tok(i)), i=1,size(tok) )
                close(unit); call pause_and_stop()
            end if
            ncond_cols = n_cols - 4
            header_seen = .true.
            deallocate(tok)
            cycle
        end if

        ! Data row
        call parse_by_quotes(line, tok)
        if (size(tok) /= n_cols) then
        print *, 'Error: row has ', size(tok), ' columns; expected ', n_cols
        close(unit); call pause_and_stop()
        end if

        cell = tok(icol_action)
        idx = find_action(actions, cell)
        if (idx == 0) then
        call append_action(actions, count_rows, uses_amount, cell)
        idx = size(actions)
        end if
        count_rows(idx) = count_rows(idx) + 1

        if ((tok(icol_out1)) /= '-') uses_amount(idx) = .true.
    end do
    close(unit)

    if (.not. header_seen) then
        print *, 'Error: no header found in ', trim(filename)
        call pause_and_stop()
    end if

    ! ---------- Allocate dtbls per action ----------
    n_tables = size(actions)
    if (n_tables == 0) then
        print *, 'Warning - no data rows found in ', trim(filename)
        return
    end if

    allocate(dtbls(n_tables))
    do t = 1, n_tables
        dtbls(t)%name = lower_case(actions(t))
        dtbls(t)%returns_amount = uses_amount(t)
        if (uses_amount(t)) allocate(dtbls(t)%amounts(count_rows(t)))
        allocate(dtbls(t)%cond(count_rows(t), ncond_cols))
    end do

    ! ---------- Second pass: fill tables ----------
    allocate(next_row(n_tables)); next_row = 0
    open(newunit=unit, file=filename, status='old', action='read', iostat=ios)
    if (ios /= 0) then
        print *, 'Error reopening ', trim(filename)
        return
    end if

    header_seen = .false.
    do
        read(unit, '(A)', iostat=ios) line
        if (ios /= 0) exit
        if (is_comment_or_blank(line)) cycle

        call parse_by_quotes(line, tok)
        if (.not. header_seen) then
        header_seen = .true.; cycle
        end if

        if (size(tok) /= n_cols) then
        print *, 'Error: row has ', size(tok), ' columns; expected ', n_cols
        close(unit); call pause_and_stop()
        end if

        ! Which table?
        cell = tok(icol_action)
        t = find_action(actions, cell)
        if (t == 0) then
        print *, 'Internal error: unknown action ', trim(cell)
        close(unit); call pause_and_stop()
        end if

        next_row(t) = next_row(t) + 1
        r = next_row(t)

        ! Out1 as amount (if used)
        if (dtbls(t)%returns_amount) dtbls(t)%amounts(r) = tok(icol_out1)

        ! Condition columns: 5..n_cols
        do c = 1, ncond_cols
        cell = tok(4 + c)
        call clean_whitespace(cell)

        ! dontcare
        if (cell == '-' .or. cell == '~' .or. cell == '') then
            dtbls(t)%cond(r,c)%dontcare = .true.
            if (allocated(dtbls(t)%cond(r,c)%items)) deallocate(dtbls(t)%cond(r,c)%items)
            cycle
        end if

        ! Split by AND/& → parts(:)
        call split_cell_conditions(cell, parts)

        ! Allocate items and fill
        if (allocated(dtbls(t)%cond(r,c)%items)) deallocate(dtbls(t)%cond(r,c)%items)
        allocate(dtbls(t)%cond(r,c)%items(size(parts)))
        do i = 1, size(parts)
            call parse_sign_and_value(trim(parts(i)), sign, val)
            dtbls(t)%cond(r,c)%items(i)%sign  = trim(sign)
            dtbls(t)%cond(r,c)%items(i)%value = trim(val)
        end do
        deallocate(parts)
        end do
    end do
    close(unit)

    ! ---------- Per-table: collect unique keywords from conditions ----------
    do t = 1, n_tables
        call collect_keywords_from_table(dtbls(t))
    end do

end subroutine import_decision_tables

logical pure function is_comment_or_blank(s)
    character(len=*), intent(in) :: s
    character(len=:), allocatable :: x
    x = s
    call clean_whitespace(x)
    is_comment_or_blank = (len_trim(x) == 0) .or. (x(1:1) == '#')
end function is_comment_or_blank

integer pure function find_col(cols, name) result(idx)
    character(len=*), intent(in) :: cols(:), name
    integer :: k
    idx = 0
    do k = 1, size(cols)
    if (lower_case(trim(cols(k))) == trim(lower_case(name))) then
        idx = k; return
    end if
    end do
end function find_col

integer pure function find_action(arr, a) result(idx)
    character(len=*), intent(in) :: arr(:), a
    integer :: k
    idx = 0
    do k = 1, size(arr)
    if (trim(arr(k)) == trim(a)) then
        idx = k; return
    end if
    end do
end function find_action

subroutine append_action(arr, cnt, use, a)
    character(len=*), allocatable, intent(inout) :: arr(:)
    integer,            allocatable, intent(inout) :: cnt(:)
    logical,            allocatable, intent(inout) :: use(:)
    character(len=*), intent(in) :: a
    character(len=32), allocatable :: tmpa(:)
    integer,            allocatable :: tmpc(:)
    logical,            allocatable :: tmpu(:)
    integer :: n
    n = size(arr)
    allocate(tmpa(n+1)); if (n>0) tmpa(1:n) = arr; tmpa(n+1) = a
    allocate(tmpc(n+1)); if (n>0) tmpc(1:n) = cnt; tmpc(n+1) = 0
    allocate(tmpu(n+1)); if (n>0) tmpu(1:n) = use; tmpu(n+1) = .false.
    call move_alloc(tmpa, arr); call move_alloc(tmpc, cnt); call move_alloc(tmpu, use)
end subroutine append_action


! Split a string on 'AND' (case-insensitive) or '&', return trimmed parts(:)
subroutine split_cell_conditions(cell, parts)
    character(len=*), intent(in)  :: cell
    character(len=64), allocatable :: parts(:)
    character(len=64) :: work, left, right
    integer :: pos_and, pos_amp, p
    logical :: did
    work = trim(cell)
    allocate(parts(1)); parts(1) = work
    do
        did = .false.
        do p = 1, size(parts)
        work = parts(p)
        pos_and = index(upper_case(work), ' AND ')
        pos_amp = index(work, '&')
        if (pos_and > 0) then
            call split_string(work, 'AND', left, right)
            parts(p) = trim(left)
            call append_str(parts, trim(right))
            did = .true.; exit
        else if (pos_amp > 0) then
            call split_string(work, '&', left, right)
            parts(p) = trim(left)
            call append_str(parts, trim(right))
            did = .true.; exit
        end if
        end do
        if (.not. did) exit
    end do
end subroutine split_cell_conditions

subroutine collect_keywords_from_table(tab)
    type(decision_table), intent(inout) :: tab
    character(len=32), allocatable :: acc(:)
    integer :: r, c, k, j
    integer :: ios
    real(rk) :: dummy
    character(len=64), allocatable :: frag(:)
    character(len=128) :: valstr
    integer :: splitpos


    allocate(acc(0))
    do r = 1, size(tab%cond,1)
        do c = 1, size(tab%cond,2)
        if (tab%cond(r,c)%dontcare) cycle
        if (.not. allocated(tab%cond(r,c)%items)) cycle
        do k = 1, size(tab%cond(r,c)%items)
            valstr = tab%cond(r,c)%items(k)%value
            ! Optionally split a simple binary expression into two fragments
            splitpos = max( index(valstr,'+'), index(valstr,'-'), index(valstr,'*'), index(valstr,'/'), index(valstr,'^') )
            if (allocated(frag)) deallocate(frag)
            if (splitpos > 0) then
            allocate(frag(2))
            frag(1) = trim(adjustl(valstr(:splitpos-1)))
            frag(2) = trim(adjustl(valstr(splitpos+1:)))
            else
            allocate(frag(1)); frag(1) = trim(valstr)
            end if

            do j = 1, size(frag)
            call clean_whitespace(frag(j))
            read(frag(j), *, iostat=ios) dummy
            if (ios == 0) cycle                 ! number => not a keyword
            if (frag(j) == '' .or. frag(j) == '-' .or. frag(j) == '~') cycle
            if (.not. any(trim(frag(j)) == trim_array(acc))) then
                call resize_1d_array(acc, size(acc)+1)
                acc(size(acc)) = trim(frag(j))
            end if
            end do
            deallocate(frag)
        end do
        end do
    end do

    if (allocated(tab%kwords)) deallocate(tab%kwords)
    if (size(acc) > 0) then
        allocate(tab%kwords(size(acc)))
        tab%kwords(:)%name = acc(:)
    else
        allocate(tab%kwords(0))
    end if
end subroutine collect_keywords_from_table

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

    ! Compares arguments with conditions indicated on the table; performs the action when a full set of condition is satisfied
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
            print *, date, ' - Decided to perform action "', trim(name), '" [',trim(adjustl(itoa(r))),'] in cell', itoa(cell_n)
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

!subroutine fill_dtbl_arguments(table_name, in_array, full_array)
 !   character(len=*), intent(in) :: table_name
  !  real(rk), allocatable, intent(in) :: in_array(:)
  !  real(rk), allocatable, intent(out) :: full_array(:)

  !  type(decision_table) :: t
    ! find table with name == table_name

  !  t = dtbls(findloc(dtbls%name, name, dim=1))
    
  !  t%

    ! look up which arguments it needs
    ! --> assuming that it received the correct arguments, distribute them according to position in table.
    !     empty arguments are filled with no_value.

!end subroutine fill_dtbl_arguments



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


subroutine fetch_dtbls_arguments(doy, gdd, h_pond, h_lyr_1, h_forecast, sim_mode, &!<--input
                                & dtbls_args                                      )!<--output
    real(rk), intent(in) :: gdd, h_pond, h_lyr_1, h_forecast
    integer, intent(in) :: doy, sim_mode
    real(rk), allocatable, intent(out) :: dtbls_args(:)
    integer, allocatable, save :: col_idx(:)

    if (.not. allocated(col_idx)) call find_dtbls_columns_order(col_idx)

    allocate(dtbls_args(maxval(col_idx)))
    dtbls_args = no_value

    dtbls_args(col_idx(1)) = real(doy, kind=rk)
    dtbls_args(col_idx(2)) = gdd
    dtbls_args(col_idx(3)) = h_pond
    dtbls_args(col_idx(4)) = h_lyr_1
    dtbls_args(col_idx(5)) = h_forecast
    dtbls_args(col_idx(6)) = real(sim_mode, kind=rk)

end subroutine fetch_dtbls_arguments

subroutine find_dtbls_columns_order(col_idx)
    integer, allocatable, intent(out) :: col_idx(:)
    character(len=1024) :: header_line
    character(len=32), dimension(99) :: column_names ! names of all columns in the dtbls file
    character(len=32), dimension(95) :: input_names  ! names of argument columns in the dtbls file (excludes the first 4: "action", and numeric 1 2 3)
    character(len=32), allocatable :: default_names(:)
    integer :: i, unit, ios, position, col_n, tot_col_n

    ! alternative to "default_names = ["DOY", "GDD", "h_pond", "h_lyr1", "h_forecast", "sim_mode" ...]", which is not standard-compliant (strings of different lengths)
    call build_character_array(default_names, "DOY", "GDD", "h_pond", "h_lyr1", "h_forecast", "sim_mode")

    ! reads the first line of paths%dtbls_file and fill column_names(:) (call normalize_whitespace and then parse using spaces)
    ! todo: eventually do it some other way that doesn't require to access the file here (input files are not supposed to be needed after initialization)
    open(newunit=unit, file=trim(paths%dtbls), status='old', action='read')
    read(unit, '(A)', iostat=ios) header_line
    if (ios /= 0) then
        print *, "Error: unable to read the first line of ", trim(paths%dtbls)
        call pause_and_stop()
    end if
    close(unit)
    call split_into_tokens(header_line, column_names, tot_col_n)

    input_names(:) = column_names(5:)
    col_n = tot_col_n - 4

    ! checks if column_names are in the expected (hard-coded) order
    if (col_n /= size(default_names)) then ! todo: make it so that it is acceptable to have LESS columns than default_names, so that newer idragra versions can deal with older input files.
        print *, "Error: detected", itoa(col_n), "columns in decision tables files, but expected", itoa(size(default_names))
        print *, "Doublecheck the first row of ", trim(paths%dtbls)
        call pause_and_stop()
    end if
    allocate(col_idx(col_n))
    do i = 1, col_n
        if (input_names(i) == default_names(i)) then
            col_idx(i) = i
        else
            position = findloc(default_names(:), input_names(i), dim=1, back=.false.)
            if (position == 0) then
                print *, 'Error: "', trim(input_names(i)), '" in ', trim(paths%dtbls),' is not a recognized column name.'
                print *, "The accepted names are: ", default_names(:), " (order can vary)."
                call pause_and_stop()
            end if
            if (position /= findloc(default_names(:), input_names(i), dim=1, back=.true.)) then
                print *, "Error: it seems that column named x appears twice in the dtbls file. Please fix the table header."
                call pause_and_stop()
            end if
            col_idx(i) = position
        end if
    end do
end subroutine find_dtbls_columns_order

subroutine build_character_array(arr,s1,s2,s3,s4,s5,s6,s7,s8,s9,s10,s11,s12,s13,s14,s15,s16,s17,s18,s19,s20,s21,s22,s23)
    character(len=*), intent(in) :: s1
    character(len=*), intent(in), optional :: s2,s3,s4,s5,s6,s7,s8,s9,s10,s11,s12,s13,s14,s15,s16,s17,s18,s19,s20,s21,s22,s23
    character(len=*), intent(out), allocatable :: arr(:)
    integer :: n
    allocate(arr(1))
    n = 1
    arr(1) = s1
    if (present(s2)) then; n=n+1; call resize_1d_array(arr,n); arr(n)=s2; end if
    if (present(s3)) then; n=n+1; call resize_1d_array(arr,n); arr(n)=s3; end if
    if (present(s4)) then; n=n+1; call resize_1d_array(arr,n); arr(n)=s4; end if
    if (present(s5)) then; n=n+1; call resize_1d_array(arr,n); arr(n)=s5; end if
    if (present(s6)) then; n=n+1; call resize_1d_array(arr,n); arr(n)=s6; end if
    if (present(s7)) then; n=n+1; call resize_1d_array(arr,n); arr(n)=s7; end if
    if (present(s8)) then; n=n+1; call resize_1d_array(arr,n); arr(n)=s8; end if
    if (present(s9)) then; n=n+1; call resize_1d_array(arr,n); arr(n)=s9; end if
    if (present(s10)) then; n=n+1; call resize_1d_array(arr,n); arr(n)=s10; end if
    if (present(s11)) then; n=n+1; call resize_1d_array(arr,n); arr(n)=s11; end if
    if (present(s12)) then; n=n+1; call resize_1d_array(arr,n); arr(n)=s12; end if
    if (present(s13)) then; n=n+1; call resize_1d_array(arr,n); arr(n)=s13; end if
    if (present(s14)) then; n=n+1; call resize_1d_array(arr,n); arr(n)=s14; end if
    if (present(s15)) then; n=n+1; call resize_1d_array(arr,n); arr(n)=s15; end if
    if (present(s16)) then; n=n+1; call resize_1d_array(arr,n); arr(n)=s16; end if
    if (present(s17)) then; n=n+1; call resize_1d_array(arr,n); arr(n)=s17; end if
    if (present(s18)) then; n=n+1; call resize_1d_array(arr,n); arr(n)=s18; end if
    if (present(s19)) then; n=n+1; call resize_1d_array(arr,n); arr(n)=s19; end if
    if (present(s20)) then; n=n+1; call resize_1d_array(arr,n); arr(n)=s20; end if
    if (present(s21)) then; n=n+1; call resize_1d_array(arr,n); arr(n)=s21; end if
    if (present(s22)) then; n=n+1; call resize_1d_array(arr,n); arr(n)=s22; end if
    if (present(s23)) then; n=n+1; call resize_1d_array(arr,n); arr(n)=s23; end if
end subroutine build_character_array

end module mod_decision_tables