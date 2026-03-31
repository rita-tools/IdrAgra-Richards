module mod_decision_tables
use mod_utility, only: rk, pause_and_stop, split_string, solve_simple_math, no_value, parse_input_line, split_txt_columns,     &
                     & clean_whitespace, resize_1d_array, move_back_one_line, lower_case, parse_sign_and_value, itop,          &
                     & trim_array, upper_case, split_into_tokens, append_str, parse_by_quotes, build_string_array, itoa, ftoa
use mod_logger, only: loge, logw, logi
use mod_databases, only: soil_db, crop_db, irr_db
use mod_settings, only: paths, opts, dtbls_column_indices, arg, is_control_cell
use mod_timing, only: consult_decision_table_time_s, timer_start, timer_stop_add
implicit none
private
public :: import_decision_tables, consult_decision_table, fetch_dtbls_arguments, update_dtbls_argument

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

type :: outputs_raw
    character(len=256), allocatable :: val1(:)
    character(len=256), allocatable :: val2(:)
    character(len=256), allocatable :: val3(:)
end type outputs_raw

type decision_table
    character(len=32) :: name = ""              ! Name of the decision table (i.e. action to be performed)
    type(keyword), allocatable :: kwords(:)     ! List of all the keywords used in the table (e.g. sowdatemin, fc1)
    type(cond_cell), allocatable :: cell(:,:)   ! List of all the conditions in the table
    type(outputs_raw) :: out                    ! raw output columns (strings)end type decision_table
end type

type(decision_table), allocatable :: dtbls(:) ! accessible at the module level

interface update_dtbls_argument
    module procedure update_arg_real
    module procedure update_arg_int
end interface

! NOTE: in the context of decision tables, arguments are always real(rk) values.
! This means that logical and integer arguments must be converted to rk. todo: will there ever be logical arguments?
contains

subroutine import_decision_tables(filename)
    character(len=*), intent(in) :: filename

    integer :: unit, ios, i, icol_action, icol_out1, icol_out2, icol_out3, n_cols, n_canon, j, pos, t, r, c, line_num
    integer, allocatable :: count_rows(:), next_row(:), map_canon_to_file(:)
    character(len=2048) :: line
    logical :: header_seen
    character(len=32),  allocatable :: actions(:), default_names(:)
    character(len=256), allocatable :: tok(:), cell
    character(len=130), allocatable :: parts(:)
    character(len=128) :: val
    character(len=2)   :: sign

    ! ---------- canonical columns ----------
    call build_string_array(default_names, &
         'DOY','GDD','h_pond','h_lyr1','h_forecast','t_soil_weighted','temp_avg','irr_method', 'crop_id')
    n_canon = size(default_names)
    call set_canonical_indices(default_names, opts%dtbls_col_idx, opts%dtbls_col_n)

    ! ---------- first pass: header + counts ----------
    header_seen = .false.
    allocate(actions(0), count_rows(0))

    open(newunit=unit, file=trim(filename), status='old', action='read', iostat=ios)
    if (ios /= 0) then
        call loge('Could not open file "'//trim(filename)//'". Is this file present in the working directory?')
        return
    end if

    icol_action = 0; icol_out1 = 0; icol_out2 = 0; icol_out3 = 0
    line_num = 0
    do
        read(unit,'(A)',iostat=ios) line
        if (ios /= 0) exit
        line_num = line_num + 1

        call clean_whitespace(line)
        if (is_comment_or_blank(line)) cycle

        if (.not. header_seen) then
            allocate(tok(99))
            call split_into_tokens(line, tok, n_cols)
            icol_action = find_col(tok, 'action')
            icol_out1   = find_col(tok, 'out1')
            icol_out2   = find_col(tok, 'out2')
            icol_out3   = find_col(tok, 'out3')
            if (icol_action == 0 .or. icol_out1 == 0 .or. icol_out2 == 0 .or. icol_out3 == 0) then
                call loge('Decision table header must contain Action, Out1, Out2, Out3.')
                call pause_and_stop()
            end if

            allocate(map_canon_to_file(n_canon)); map_canon_to_file = 0
            do j = 1, n_canon
                pos = find_col(tok, default_names(j))
                if (pos > 0) then
                    map_canon_to_file(j) = pos
                else
                    call logw('Column "'//trim(default_names(j))//'" not found in decision table. Will be treated as dontcare')
                    map_canon_to_file(j) = 0
                end if
            end do
            header_seen = .true.
            cycle
        end if

        call parse_by_quotes(line, tok)
        if (size(tok) /= n_cols) then
            call loge('Decision table "'//trim(filename)//'" has '//itoa(size(tok))// &
                    ' columns at line '//itoa(line_num)//'; expected '//itoa(n_cols)//'.')
            call pause_and_stop()
        end if

        cell = tok(icol_action)
        pos  = find_action(actions, cell)
        if (pos == 0) then
            call append_action(actions, count_rows, cell)
            pos = size(actions)
        end if
        count_rows(pos) = count_rows(pos) + 1
    end do

    if (.not. header_seen) then
        call loge('Error: no header found in '//trim(filename))
        call pause_and_stop()
    end if

    ! ---------- allocate dtbls per action (canonical width + outputs) ----------
    if (allocated(dtbls)) deallocate(dtbls)
    allocate(dtbls(size(actions)))

    do t = 1, size(actions)
        dtbls(t)%name = lower_case(actions(t))
        allocate(dtbls(t)%cell(count_rows(t), n_canon))
        allocate(dtbls(t)%out%val1(count_rows(t)))
        allocate(dtbls(t)%out%val2(count_rows(t)))
        allocate(dtbls(t)%out%val3(count_rows(t)))
    end do

    ! ---------- second pass: fill ----------
    allocate(next_row(size(actions))); next_row = 0
    rewind(unit); header_seen = .false.

    line_num = 0
    do
        line_num = line_num + 1
        read(unit,'(A)',iostat=ios) line
        if (ios /= 0) exit
        if (is_comment_or_blank(line)) cycle

        call parse_by_quotes(line, tok)
        if (.not. header_seen) then
            header_seen = .true.; cycle
        end if

        cell = tok(icol_action)
        t = find_action(actions, cell)
        if (t == 0) then
            call loge('Unknown action ("'//trim(cell)//'") found in decision table')
            call pause_and_stop()
        end if

        next_row(t) = next_row(t) + 1
        r = next_row(t)

        ! Store raw outputs
        dtbls(t)%out%val1(r) = tok(icol_out1)
        dtbls(t)%out%val2(r) = tok(icol_out2)
        dtbls(t)%out%val3(r) = tok(icol_out3)

        ! Fill canonical condition columns
        do j = 1, n_canon
            c = j
            if (map_canon_to_file(j) == 0) then
                dtbls(t)%cell(r,c)%dontcare = .true.
                if (allocated(dtbls(t)%cell(r,c)%items)) deallocate(dtbls(t)%cell(r,c)%items)
                cycle
            end if

            cell = tok(map_canon_to_file(j))
            if (cell == '-' .or. cell == '~' .or. cell == '') then
                dtbls(t)%cell(r,c)%dontcare = .true.
                if (allocated(dtbls(t)%cell(r,c)%items)) deallocate(dtbls(t)%cell(r,c)%items)
                cycle
            end if

            call split_cell_conditions(cell, parts)

            if (allocated(dtbls(t)%cell(r,c)%items)) deallocate(dtbls(t)%cell(r,c)%items)
            allocate(dtbls(t)%cell(r,c)%items(size(parts)))
            do i = 1, size(parts)
                call parse_sign_and_value(trim(parts(i)), sign, val)
                dtbls(t)%cell(r,c)%items(i)%sign  = trim(sign)
                dtbls(t)%cell(r,c)%items(i)%value = trim(val)
            end do
            deallocate(parts)
        end do
    end do
    close(unit)

    ! ---------- keywords per table ----------
    do t = 1, size(dtbls)
        call collect_keywords_from_table(dtbls(t))
    end do
end subroutine import_decision_tables

subroutine set_canonical_indices(names, idx, ncanon)
  character(len=32), intent(in) :: names(:)
  type(dtbls_column_indices), intent(out) :: idx
  integer, intent(out) :: ncanon
  integer :: i
  idx = dtbls_column_indices()   ! zero everything
  ncanon = size(names)
  do i = 1, ncanon
    select case (lower_case(names(i)))
    case('doy');             idx%doy = i
    case('gdd');             idx%gdd = i
    case('h_pond');          idx%h_pond = i
    case('h_lyr1','h_lyr_1');idx%h_lyr1 = i
    case('h_forecast');      idx%h_forecast = i
    case('t_soil_weighted'); idx%t_soil_weighted = i
    case('temp_avg');        idx%temp_avg = i
    case('irr_method');      idx%irr_method = i
    case('crop_id');         idx%crop_id = i
    case default
        call logw('There are no matching options%dtbls_col_idx field for canonical decision table column name "'//names(i)//'".')
    end select
  end do
end subroutine set_canonical_indices

pure function is_comment_or_blank(string) result(is_cob)
    character(len=*), intent(in) :: string
    logical :: is_cob
    character(len=:), allocatable :: temp_string
    temp_string = string
    call clean_whitespace(temp_string)
    is_cob = (len_trim(temp_string) == 0) .or. (temp_string(1:1) == '#')
end function is_comment_or_blank

pure function find_col(cols, name) result(idx)
    character(len=*), intent(in) :: cols(:), name
    integer :: idx, k
    idx = 0
    do k = 1, size(cols)
    if (lower_case(trim(cols(k))) == trim(lower_case(name))) then
        idx = k; return
    end if
    end do
end function find_col

pure function find_action(arr, a) result(idx)
    character(len=*), intent(in) :: arr(:), a
    integer :: k, idx
    idx = 0
    do k = 1, size(arr)
        if (trim(lower_case(arr(k))) == trim(lower_case(a))) then
            idx = k; return
        end if
    end do
end function find_action

subroutine append_action(arr, cnt, a)
    character(len=*), allocatable, intent(inout) :: arr(:)
    integer,          allocatable, intent(inout) :: cnt(:)
    character(len=*), intent(in) :: a
    character(len=32), allocatable :: tmpa(:)
    integer,          allocatable :: tmpc(:)
    integer :: n
    n = size(arr)
    allocate(tmpa(n+1)); if (n>0) tmpa(1:n) = arr; tmpa(n+1) = a
    allocate(tmpc(n+1)); if (n>0) tmpc(1:n) = cnt; tmpc(n+1) = 0
    call move_alloc(tmpa, arr); call move_alloc(tmpc, cnt)
end subroutine append_action

! Split a string on 'AND' (case-insensitive) or '&', return trimmed parts(:)
subroutine split_cell_conditions(cell, parts)
    character(len=*), intent(in)  :: cell
    character(len=130), allocatable :: parts(:)
    character(len=130) :: work, left, right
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
                call split_string(work, work(pos_and:pos_and+4), left, right)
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
    character(len=32), allocatable :: kwords_list(:)
    integer :: r, c, k
    character(len=128) :: valstr

    ! ---- body ----
    allocate(kwords_list(0))

    ! Conditions
    do r = 1, size(tab%cell,1)
        do c = 1, size(tab%cell,2)
            if (tab%cell(r,c)%dontcare) cycle
            if (.not. allocated(tab%cell(r,c)%items)) cycle
            do k = 1, size(tab%cell(r,c)%items)
                valstr = tab%cell(r,c)%items(k)%value
                call maybe_add_fragments(valstr, kwords_list)
            end do
        end do
    end do

    ! Outputs (raw)
    if (allocated(tab%out%val1)) then
        do r = 1, size(tab%out%val1); call maybe_add_fragments(tab%out%val1(r), kwords_list); end do
    end if
    if (allocated(tab%out%val2)) then
        do r = 1, size(tab%out%val2); call maybe_add_fragments(tab%out%val2(r), kwords_list); end do
    end if
    if (allocated(tab%out%val3)) then
        do r = 1, size(tab%out%val3); call maybe_add_fragments(tab%out%val3(r), kwords_list); end do
    end if

    if (allocated(tab%kwords)) deallocate(tab%kwords)
    if (size(kwords_list) > 0) then
        allocate(tab%kwords(size(kwords_list)))
        tab%kwords(:)%name = kwords_list(:)
    else
        allocate(tab%kwords(0))
    end if
end subroutine collect_keywords_from_table

subroutine maybe_add_fragments(s, kwords_list)
    character(len=*), intent(in) :: s
    character(len=32), allocatable, intent(inout) :: kwords_list(:)
    character(len=64), allocatable :: frag(:)
    real(rk) :: a_real_number
    integer :: sp, ios, j
    character(len=64) :: t
    t = trim(s)
    if (t == '' .or. t == '-' .or. t == '~') return

    sp = max(index(t,'+'), index(t,'-'), index(t,'*'), index(t,'/'), index(t,'^'))

    if (allocated(frag)) deallocate(frag)
    if (sp > 0) then
        allocate(frag(2))
        frag(1) = trim(adjustl(t(:sp-1)))
        frag(2) = trim(adjustl(t(sp+1:)))
    else
        allocate(frag(1)); frag(1) = t
    end if

    do j = 1, size(frag)
        read(frag(j), *, iostat=ios) a_real_number
        if (ios == 0) cycle                ! numeric
        if (frag(j) == '' .or. frag(j) == '-' .or. frag(j) == '~') cycle
        if (.not. any(trim(frag(j)) == trim_array(kwords_list))) then
            call resize_1d_array(kwords_list, size(kwords_list)+1)
            kwords_list(size(kwords_list)) = trim(frag(j))
        end if
    end do
    deallocate(frag)
end subroutine maybe_add_fragments


subroutine consult_decision_table(name, arguments, cell_n, date, decision, out1, out2, out3,  &
                                 & c_id, s_id, irr_method, et_frac, p_raw, next_c_id)
    character(len=*), intent(in) :: name ! i.e. 'sow', 'harvest', 'irrigate', etc.
    real(rk),         intent(in) :: arguments(:)
    integer,          intent(in) :: cell_n
    character(len=10),intent(in) :: date
    logical,          intent(out):: decision
    real(rk), optional, intent(out) :: out1, out2, out3
    integer,  optional, intent(in) :: s_id, c_id, irr_method, next_c_id
    real(rk), optional, intent(in) :: et_frac(:), p_raw

    type(decision_table) :: table
    integer :: t, r, c, i
    integer(kind=8) :: timer_clock_start
    character(len=256) :: s

    call timer_start(timer_clock_start)

    decision = .false.
    if (present(out1)) out1 = no_value
    if (present(out2)) out2 = no_value
    if (present(out3)) out3 = no_value

    ! find table
    t = findloc(dtbls%name, name, dim=1)
    if (t == 0) then
        call loge("The program tried to access decision table entries with action "//trim(name)//", but none was found."//&
                 &" Ensure that your decision table file("//trim(paths%dtbls)//") contains at least one entry with this name.")
        call pause_and_stop()
    end if
    table = dtbls(t)

    ! resolve keywords used anywhere in this table
    call keywords_to_real_values(table%kwords(:)%name, table%kwords(:)%value,                                &
                                & s_id=s_id, c_id=c_id, p_raw=p_raw, irr_method=irr_method, et_frac=et_frac, &
                                & next_c_id=next_c_id                                                        )

    ! evaluate rows
    do r = 1, size(table%cell, 1)
        do c = 1, size(table%cell, 2)
            if (table%cell(r,c)%dontcare) then
                table%cell(r,c)%is_satisfied = .true.
            else
                table%cell(r,c)%items(:)%is_satisfied = .false.
                do i = 1, size(table%cell(r,c)%items)
                    call compare_condition(arguments(c), table%kwords(:)%name, table%kwords(:)%value, table%cell(r,c)%items(i))
                    if (all(table%cell(r,c)%items(:)%is_satisfied)) then
                        table%cell(r,c)%is_satisfied = .true.
                    else
                        table%cell(r,c)%is_satisfied = .false.
                    end if
                end do
            end if
            if (.not. table%cell(r,c)%is_satisfied) exit ! skips to next row if any condition in this row is not satisfied (avoids unnecessary checks in long tables)
        end do

        if (all(table%cell(r,:)%is_satisfied)) then
            decision = .true.
            if (is_control_cell(cell_n)) then
                call logi('Performing action "'//trim(name)//'" ['//itoa(r)//']', date, cell_n)
            end if

            ! Evaluate outputs on demand
            if (present(out1)) then
                s = trim(table%out%val1(r))
                if (s /= '' .and. s /= '-' .and. s /= '~') &
                    call parse_condition_string(s, table%kwords(:)%name, table%kwords(:)%value, out1)
            end if
            if (present(out2)) then
                s = trim(table%out%val2(r))
                if (s /= '' .and. s /= '-' .and. s /= '~') &
                    call parse_condition_string(s, table%kwords(:)%name, table%kwords(:)%value, out2)
            end if
            if (present(out3)) then
                s = trim(table%out%val3(r))
                if (s /= '' .and. s /= '-' .and. s /= '~') &
                    call parse_condition_string(s, table%kwords(:)%name, table%kwords(:)%value, out3)
            end if

            exit
        end if
    end do

    call timer_stop_add(timer_clock_start, consult_decision_table_time_s)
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
            call loge('Found an unknown sign ("'//trim(cond%sign)//'")when interpreting decision table.')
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

    allocate(part(1), val(1))
    part(1) = string
    val(1)  = 0.0_rk

    ! Find operator (single-operator expressions)
    split = max(index(string, '+'), index(string, '-'), index(string, '*'), index(string, '/'), index(string, '^'))

    if (split > 0) then
        expr = string
        operator = string(split:split)
        deallocate(part, val)
        allocate(part(2), val(2))
        val = 0.0_rk
        call split_string(expr, operator, part(1), part(2))
    end if

    do i = 1, size(part)
        ! 1) Try numeric
        read(part(i), *, iostat=ios) val(i)
        if (ios /= 0) then
            ! 2) Try keyword
            kword_idx = find_key(kwords_names, trim(part(i)))
            if (kword_idx > 0) then
                val(i) = kwords_values(kword_idx)
            else
                call loge('Unable to parse string "'//trim(part(i))//'" as a numeric value or keyword. &
                         &It appears to be a non-numeric string not present in the keyword list.')
                call pause_and_stop()
            end if
        end if
    end do

    if (size(part) == 1) then
        num_value = val(1)
    else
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

subroutine keywords_to_real_values(keywords, values, s_id, c_id, irr_method, et_frac, p_raw, next_c_id)
    character(len=32), intent(in) :: keywords(:)
    integer, intent(in), optional :: s_id, c_id, irr_method, next_c_id
    real(rk), intent(in), optional :: p_raw, et_frac(:)
    real(rk), intent(out) :: values(:)

    integer :: i

    ! used to suggest similar keywords in case of typos
    character(:), allocatable :: did_you_mean

    ! In verbose mode, makes sure that the optional arguments needed to access the keywords were passed to the subroutine
    if (arg%verbose) then
        call check_keyword_accessibility(keywords, s_id, c_id, irr_method, et_frac, p_raw)
    end if

    do i = 1, size(keywords)
        select case (trim(lower_case(keywords(i))))
            case('h_fc1')
                values(i) = soil_db(s_id)%t_fc(1) * soil_db(s_id)%thickness(1)
            case('h_sat1')
                values(i) = soil_db(s_id)%t_sat(1) * soil_db(s_id)%thickness(1)
            case('sowdatemin','sow_date_min')
                values(i) = crop_db(c_id)%sow_date_min
            case('sowdelaymax', 'sow_delay_max')
                values(i) = crop_db(c_id)%sow_delay_max
            case('harvdatemax', 'harv_date_max')
                values(i) = crop_db(c_id)%harv_date_max
            case('gddmaturity', 'gdd_maturity', 'gdd_max')
                values(i) = maxval(crop_db(c_id)%gdd_prog(:))
            case('t_trigger')
                values(i) = calc_t_trigger(s_id, irr_method, et_frac, p_raw)
            case('t_sat')
                values(i) = calc_t_weighted(et_frac, soil_db(s_id)%t_sat(:))
            case('temp_lim')
                values(i) = crop_db(c_id)%temp_lim
            case('temp_crit')
                values(i) = crop_db(c_id)%temp_crit
            case('temp_cutoff')
                values(i) = crop_db(c_id)%temp_cutoff
            case('temp_base')
                values(i) = crop_db(c_id)%temp_base
            case('irr_method')
                values(i) = real(irr_method, rk)
            case('irrstart', 'irr_start')
                values(i) = real(opts%irr_s_start%doy, rk)
            case('irrend', 'irr_end')
                values(i) = real(opts%irr_s_end%doy, rk)
            case('t_fc')
                values(i) = sum(soil_db(s_id)%t_fc(:) * et_frac(:)) ! todo: check logic
            case('sowdateminnextcrop', 'next_crop_sow_date_min', 'next_sow_date_min')
                values(i) = crop_db(next_c_id)%sow_date_min
            case('prepdaysnextcrop', 'next_crop_prep_days', 'next_prep_days')
                values(i) = crop_db(next_c_id)%crops_overlap
            case default
                call suggest_keyword(trim(keywords(i)), did_you_mean)
                call loge('Could not assign a value to keyword "'//trim(keywords(i))//'" when interpreting decision table.' &
                         &//trim(did_you_mean)//&
                         &' If you need to add a new keyword, look for this error message in the code; &
                         &there, add a new case for your keyword following the commented-out preset (just below).')
                call pause_and_stop()
!           case('your_keyword') note: lowercase is required
!               values(i) = keyword_value(within)%the_code (note that it might be necessary to pass additional arguments to this subroutine)
        end select
    end do
end subroutine keywords_to_real_values

!----------------------- "Keyword not recognized. Did you mean...?" -----------------------------
subroutine suggest_keyword(got, msg)
    character(len=*), intent(in)  :: got
    character(len=:), allocatable, intent(out) :: msg

    integer :: i, la, best_idx(3), best_d(3), d, k, thresh
    character(len=:), allocatable :: gnorm
    character(len=:), allocatable :: anorm_i
    character(len=256) :: line
    character(len=32), parameter :: allowed_keys(*) = [character(len=32) :: &
    'h_fc1','h_sat1','sow_date_min','sow_delay_max','harv_date_max','gdd_maturity','gdd_max','t_trigger','t_sat','temp_lim', &
    'temp_crit','temp_cutoff','temp_base','irr_method','t_fc','next_crop_sow_date_min','next_crop_prep_days', 'irr_start', &
    'irr_end']

    gnorm = normalize_key(got)
    la = len_trim(gnorm)

    best_d  = huge(0)
    best_idx = 0

    do i = 1, size(allowed_keys)
        anorm_i = normalize_key(allowed_keys(i))
        d = lev_dist(gnorm, anorm_i)
        ! insert into top-3 (simple partial selection)
        if (d < best_d(1)) then
        best_d = [d, best_d(1), best_d(2)]
        best_idx = [i, best_idx(1), best_idx(2)]
        else if (d < best_d(2)) then
        best_d(2:) = [d, best_d(2)]
        best_idx(2:) = [i, best_idx(2)]
        else if (d < best_d(3)) then
        best_d(3) = d; best_idx(3) = i
        end if
    end do

    ! dynamic threshold: 1/2/3 edits for short/med/long keys
    if (la <= 4) then
        thresh = 1
    else if (la <= 8) then
        thresh = 2
    else
        thresh = 3
    end if

    ! Build message
    line = ''
    k = 0
    if (best_idx(1) /= 0 .and. best_d(1) <= thresh) then
        if (best_idx(2) /= 0 .and. best_d(2) <= thresh) then
        if (best_idx(3) /= 0 .and. best_d(3) <= thresh) then
            line = 'Did you mean "'//trim(allowed_keys(best_idx(1)))//'", "'// &
                trim(allowed_keys(best_idx(2)))//'" or "'//trim(allowed_keys(best_idx(3)))//'"?'
        else
            line = 'Did you mean "'//trim(allowed_keys(best_idx(1)))//'" or "'// &
                trim(allowed_keys(best_idx(2)))//'"?'
        end if
        else
        line = 'Did you mean "'//trim(allowed_keys(best_idx(1)))//'"?'
        end if
    end if

    msg = trim(line)
end subroutine suggest_keyword

! Normalizes a string by removing underscores and spaces
pure function normalize_key(s) result(t)
    character(len=*), intent(in) :: s
    character(len=len_trim(s))   :: t
    integer :: i, c, n
    t = ''; n = 0
    do i = 1, len_trim(s)
        if (s(i:i) == '_' .or. s(i:i) == ' ') cycle
        c = iachar(s(i:i))
        n = n + 1
        t(n:n) = merge(achar(c+32), s(i:i), c>=iachar('A') .and. c<=iachar('Z'))
    end do
    if (n < len(t)) t = t(:n)
end function normalize_key

! Levenshtein distance between strings a and b
pure function lev_dist(a, b) result(d)
    character(len=*), intent(in) :: a, b
    integer :: d, i, j, la, lb
    integer, allocatable :: dp(:,:)
    la = len_trim(a); lb = len_trim(b)
    if (la == 0) then; d = lb; return; end if
    if (lb == 0) then; d = la; return; end if
    allocate(dp(0:la,0:lb))
    dp(:,0) = [(i, i=0,la)]
    dp(0,:) = [(j, j=0,lb)]
    do i = 1, la
        do j = 1, lb
        dp(i,j) = min(min(dp(i-1,j)+1, dp(i,j-1)+1), &
                     & dp(i-1,j-1) + merge(0,1, a(i:i)==b(j:j)))
        end do
    end do
    d = dp(la,lb)
    deallocate(dp)
end function lev_dist
!--------------------------------------------------------------------------------------

subroutine check_keyword_accessibility(kwords, s_id, c_id, irr_method, et_frac, p_raw)
    character(len=*), intent(in) :: kwords(:)
    integer,           intent(in), optional :: s_id, c_id, irr_method
    real(rk),          intent(in), optional :: p_raw, et_frac(:)

    ! A small, explicit spec for what each keyword requires
    type :: kw_reqs
        logical :: known = .false.
        logical :: sid   = .false.
        logical :: cid   = .false.
        logical :: irr   = .false.
        logical :: et    = .false.
        logical :: praw  = .false.
    end type kw_reqs

    integer :: i
    character(len=32) :: kw
    type(kw_reqs) :: req
    logical :: has_sid, has_cid, has_irr, has_et, has_praw

    ! Presence computed once
    has_sid  = present(s_id)
    has_cid  = present(c_id)
    has_irr  = present(irr_method)
    has_et   = present(et_frac)
    has_praw = present(p_raw)

    do i = 1, size(kwords)
        kw  = trim(lower_case(kwords(i)))
        req = keywords_requirements(kw)

        ! Unknown keywords are handled in the main SELECT CASE; skip here.
        if (.not. req%known) cycle

        if ( (req%sid  .and. .not. has_sid ) .or. &
             (req%cid  .and. .not. has_cid ) .or. &
             (req%irr  .and. .not. has_irr ) .or. &
             (req%et   .and. .not. has_et  ) .or. &
             (req%praw .and. .not. has_praw) ) then

            call logw("Missing required arguments for keyword '"//trim(kw)//"':")
            if (req%sid  .and. .not. has_sid ) print *, "  -> needs s_id"
            if (req%cid  .and. .not. has_cid ) print *, "  -> needs c_id"
            if (req%irr  .and. .not. has_irr ) print *, "  -> needs irr_method"
            if (req%et   .and. .not. has_et  ) print *, "  -> needs et_frac"
            if (req%praw .and. .not. has_praw) print *, "  -> needs p_raw"
            print *, "the above variable(s) must be passed to the consult_decision_table subroutine."
            print *, "Although this keyword is recognized, it might not be possible to use it for all actions"
            print *, "(e.g., minimum sowing date shouldn't affect irrigation decisions)"
            print *, "If you think this keyword is relevant for deciding wheter to perform this action, let the developers know."
            call pause_and_stop()
        end if
    end do
contains
    pure function keywords_requirements(kw_in) result(r)
        character(len=*), intent(in) :: kw_in
        type(kw_reqs) :: r
        character(len=32) :: k

        k = trim(kw_in)

        select case (k)
            ! Needs soil id only
            case('h_fc1','h_sat1')
                r%known = .true.; r%sid = .true.

            ! Needs crop id only
            case('sowdatemin','sowdelaymax','harvdatemax','gddmaturity')
                r%known = .true.; r%cid = .true.

            ! Needs soil id + et_frac
            case('t_sat')
                r%known = .true.; r%sid = .true.; r%et = .true.

            ! Needs soil id + et_frac + irr_method + p_raw
            case('t_trigger')
                r%known = .true.; r%sid = .true.; r%irr = .true.; r%et = .true.; r%praw = .true.

            ! Unknown keyword: leave r%known = .false.
            case default
                continue
        end select
    end function keywords_requirements
end subroutine check_keyword_accessibility

pure subroutine fetch_dtbls_arguments(doy, gdd, h_pond, h_lyr1, h_forecast, t_soil_weighted, temp_avg, irr_method, crop_id, &
                                     & dtbl_args)
    integer,  intent(in) :: doy, irr_method, crop_id
    real(rk), intent(in) :: gdd, h_pond, h_lyr1, h_forecast, t_soil_weighted, temp_avg
    real(rk), intent(out) :: dtbl_args(:)

    dtbl_args = no_value

    dtbl_args(opts%dtbls_col_idx%doy)             = real(doy, rk)
    dtbl_args(opts%dtbls_col_idx%gdd)             = gdd
    dtbl_args(opts%dtbls_col_idx%h_pond)          = h_pond
    dtbl_args(opts%dtbls_col_idx%h_lyr1)          = h_lyr1
    dtbl_args(opts%dtbls_col_idx%h_forecast)      = h_forecast
    dtbl_args(opts%dtbls_col_idx%t_soil_weighted) = t_soil_weighted
    dtbl_args(opts%dtbls_col_idx%temp_avg)        = temp_avg
    dtbl_args(opts%dtbls_col_idx%irr_method)      = real(irr_method, rk)
    dtbl_args(opts%dtbls_col_idx%crop_id)         = real(crop_id, rk)
end subroutine

pure subroutine update_arg_real(args, icol, value)
  real(rk), intent(inout) :: args(:)
  integer,  intent(in)    :: icol
  real(rk), intent(in)    :: value
  if (icol>=1 .and. icol<=size(args)) args(icol) = value
end subroutine

pure subroutine update_arg_int(args, icol, ival)
  real(rk), intent(inout) :: args(:)
  integer,  intent(in)    :: icol, ival
  if (icol>=1 .and. icol<=size(args)) args(icol) = real(ival, rk)
end subroutine

! todo: verify logic
pure function calc_t_trigger(s_id, method, et_frac, p) result(t_trigger)
    integer, intent(in) :: s_id, method
    real(rk), intent(in) :: et_frac(:), p
    real(rk) :: thickness, h_fc, h_wp, raw, h_trigger_lyr, t_trigger
    integer :: i

    t_trigger = 0
    do i = 1, soil_db(s_id)%num_layers
        thickness = soil_db(s_id)%thickness(i)
        h_fc = soil_db(s_id)%t_fc(i) * thickness
        h_wp = soil_db(s_id)%t_wp(i) * thickness
        raw = (h_fc - h_wp) * p
        h_trigger_lyr = (h_fc - raw * irr_db(method)%trigger) * et_frac(i) ! et_frac is used as weight
        t_trigger = t_trigger + h_trigger_lyr / thickness
    end do
end function

! Using the current et_frac as weight, averages the value of theta (volumetric water content) throughout the profile.
pure function calc_t_weighted(et_frac, t_layers) result(t_weighted)
    real(rk), intent(in) :: et_frac(:), t_layers(:)
    real(rk) :: t_weighted
    integer :: i

    t_weighted = 0
    do i = 1, size(t_layers)
        t_weighted = t_weighted + t_layers(i) * et_frac(i)
    end do
end function calc_t_weighted

end module mod_decision_tables
