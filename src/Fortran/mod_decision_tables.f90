module mod_decision_tables
use mod_utility, only: rk, pause_and_stop, split_string, no_value, clean_whitespace, resize_1d_array, lower_case, &
                     & parse_sign_and_value, upper_case, split_into_tokens, append_str, parse_by_quotes,         &
                     & build_string_array, itoa
use mod_logger, only: loge, logw, logi
use mod_databases, only: soil_db, crop_db, irr_db
use mod_settings, only: paths, opts, dtbls_column_indices, arg, is_control_cell
use mod_timing, only: consult_decision_table_time_s, timer_start, timer_stop_add
implicit none
private
public :: import_decision_tables, consult_decision_table, fetch_dtbls_arguments, update_dtbls_argument

integer, parameter :: token_literal = 1, token_keyword = 2, token_operator = 3
integer, parameter :: op_lparen = 0, op_add = 1, op_sub = 2, op_mul = 3, op_div = 4, op_pow = 5, op_neg = 6
integer, parameter :: sign_lt = 1, sign_le = 2, sign_gt = 3, sign_ge = 4, sign_eq = 5, sign_ne = 6

type :: expr_token
    integer :: kind
    real(rk) :: literal
    integer :: keyword_idx
    integer :: op_code
end type

type keyword
    character(len=32) :: name = ""
    real(rk)          :: value = 0._rk
    logical           :: static = .false. ! todo: If .true., the value isn't recalculated every time the decision table is consulted.
end type keyword

type :: condition
    integer :: sign_code
    integer :: expr_start = 0
    integer :: expr_len = 0
    character(len=2)  :: sign             ! e.g. '>=', '<=', '==', etc.
    character(len=128) :: value
end type

type :: cond_cell
    type(condition), allocatable :: items(:)   ! 0..N conditions for this cell
    logical :: dontcare = .false.              ! optional flag for '-'
end type

type :: outputs_raw
    character(len=256), allocatable :: val1(:)
    character(len=256), allocatable :: val2(:)
    character(len=256), allocatable :: val3(:)
end type outputs_raw

type :: outputs_compiled
    logical, allocatable :: has1(:)
    logical, allocatable :: has2(:)
    logical, allocatable :: has3(:)
    integer, allocatable :: start1(:)
    integer, allocatable :: start2(:)
    integer, allocatable :: start3(:)
    integer, allocatable :: len1(:)
    integer, allocatable :: len2(:)
    integer, allocatable :: len3(:)
end type outputs_compiled

type decision_table
    character(len=32) :: name = ""              ! Name of the decision table (i.e. action to be performed)
    type(keyword), allocatable :: kwords(:)     ! List of all the keywords used in the table (e.g. sowdatemin, fc1)
    type(cond_cell), allocatable :: cell(:,:)   ! List of all the conditions in the table
    type(outputs_raw) :: out                    ! raw output columns (strings)end type decision_table
    type(outputs_compiled) :: out_expr
    type(expr_token), allocatable :: expr_token_list(:)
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
    character(len=256), allocatable :: parts(:)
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
                dtbls(t)%cell(r,c)%items(i)%sign_code = sign_to_code(sign)
            end do
            deallocate(parts)
        end do
    end do
    close(unit)

    ! ---------- keywords per table ----------
    do t = 1, size(dtbls)
        call collect_keywords_from_table(dtbls(t))
        call compile_table_expressions(dtbls(t))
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
    character(len=256), allocatable :: parts(:)
    character(len=256) :: work, left, right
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
    integer :: i, n, start
    character(len=32) :: keyword_name
    character(len=256) :: t

    t = trim(s)
    if (t == '' .or. t == '-' .or. t == '~') return

    i = 1
    n = len_trim(t)
    do while (i <= n)
        if (is_number_start(t, i, n)) then
            call skip_number(t, i, n)
        else if (is_identifier_start(t(i:i))) then
            start = i
            i = i + 1
            do while (i <= n .and. is_identifier_char(t(i:i)))
                i = i + 1
            end do
            if (i - start > len(keyword_name)) then
                call loge('Keyword "'//trim(t(start:i-1))//'" is too long in decision table expression "'//trim(t)//'".')
                call pause_and_stop()
            end if
            keyword_name = t(start:i-1)
            if (find_key(kwords_list, trim(keyword_name)) == 0) then
                call resize_1d_array(kwords_list, size(kwords_list)+1)
                kwords_list(size(kwords_list)) = trim(keyword_name)
            end if
        else
            i = i + 1
        end if
    end do
end subroutine maybe_add_fragments

subroutine compile_table_expressions(tab)
    type(decision_table), intent(inout) :: tab
    integer :: r, c, k, nrows
    type(expr_token), allocatable :: expr(:)

    if (allocated(tab%expr_token_list)) deallocate(tab%expr_token_list)
    allocate(tab%expr_token_list(0))

    do r = 1, size(tab%cell,1)
        do c = 1, size(tab%cell,2)
            if (tab%cell(r,c)%dontcare) cycle
            if (.not. allocated(tab%cell(r,c)%items)) cycle
            do k = 1, size(tab%cell(r,c)%items)
                call compile_expression(tab%cell(r,c)%items(k)%value, tab%kwords(:)%name, expr)
                call append_compiled_expression(tab%expr_token_list, expr, &
                                              & tab%cell(r,c)%items(k)%expr_start, tab%cell(r,c)%items(k)%expr_len)
            end do
        end do
    end do

    nrows = size(tab%out%val1)
    if (allocated(tab%out_expr%has1)) deallocate(tab%out_expr%has1, tab%out_expr%has2, tab%out_expr%has3)
    if (allocated(tab%out_expr%start1)) deallocate(tab%out_expr%start1, tab%out_expr%start2, tab%out_expr%start3)
    if (allocated(tab%out_expr%len1)) deallocate(tab%out_expr%len1, tab%out_expr%len2, tab%out_expr%len3)
    allocate(tab%out_expr%has1(nrows), tab%out_expr%has2(nrows), tab%out_expr%has3(nrows))
    allocate(tab%out_expr%start1(nrows), tab%out_expr%start2(nrows), tab%out_expr%start3(nrows))
    allocate(tab%out_expr%len1(nrows), tab%out_expr%len2(nrows), tab%out_expr%len3(nrows))
    tab%out_expr%start1 = 0; tab%out_expr%start2 = 0; tab%out_expr%start3 = 0
    tab%out_expr%len1 = 0; tab%out_expr%len2 = 0; tab%out_expr%len3 = 0

    do r = 1, nrows
        tab%out_expr%has1(r) = expression_is_present(tab%out%val1(r))
        tab%out_expr%has2(r) = expression_is_present(tab%out%val2(r))
        tab%out_expr%has3(r) = expression_is_present(tab%out%val3(r))
        if (tab%out_expr%has1(r)) then
            call compile_expression(tab%out%val1(r), tab%kwords(:)%name, expr)
            call append_compiled_expression(tab%expr_token_list, expr, tab%out_expr%start1(r), tab%out_expr%len1(r))
        end if
        if (tab%out_expr%has2(r)) then
            call compile_expression(tab%out%val2(r), tab%kwords(:)%name, expr)
            call append_compiled_expression(tab%expr_token_list, expr, tab%out_expr%start2(r), tab%out_expr%len2(r))
        end if
        if (tab%out_expr%has3(r)) then
            call compile_expression(tab%out%val3(r), tab%kwords(:)%name, expr)
            call append_compiled_expression(tab%expr_token_list, expr, tab%out_expr%start3(r), tab%out_expr%len3(r))
        end if
    end do
end subroutine compile_table_expressions

logical function expression_is_present(s) result(is_present)
    character(len=*), intent(in) :: s
    character(len=256) :: t

    t = trim(adjustl(s))
    is_present = (t /= '' .and. t /= '-' .and. t /= '~')
end function expression_is_present

subroutine compile_expression(expression, kwords_names, expr)
    character(len=*), intent(in) :: expression
    character(len=32), intent(in) :: kwords_names(:)
    type(expr_token), allocatable, intent(out) :: expr(:)

    integer, allocatable :: op_stack(:)
    integer :: i, n, n_ops, idx, op
    character(len=256) :: work
    character(len=32) :: keyword_name
    logical :: expect_operand

    work = trim(adjustl(expression))
    n = len_trim(work)
    if (n == 0) then
        call loge('Found an empty decision table expression.')
        call pause_and_stop()
    end if

    if (allocated(expr)) deallocate(expr)
    allocate(expr(0))
    allocate(op_stack(max(1, n+1)))
    n_ops = 0
    i = 1
    expect_operand = .true.

    do while (i <= n)
        if (work(i:i) == ' ' .or. work(i:i) == char(9)) then
            i = i + 1
        else if (is_number_start(work, i, n)) then
            call append_number_token(work, i, n, expr)
            expect_operand = .false.
        else if (is_identifier_start(work(i:i))) then
            call read_identifier(work, i, n, keyword_name)
            idx = find_key(kwords_names, trim(keyword_name))
            if (idx == 0) then
                call loge('Unknown keyword "'//trim(keyword_name)//'" in decision table expression "'//trim(work)//'".')
                call pause_and_stop()
            end if
            call append_keyword_token(expr, idx)
            expect_operand = .false.
        else if (work(i:i) == '(') then
            n_ops = n_ops + 1
            op_stack(n_ops) = op_lparen
            expect_operand = .true.
            i = i + 1
        else if (work(i:i) == ')') then
            call close_parenthesis(work, op_stack, n_ops, expr)
            expect_operand = .false.
            i = i + 1
        else if (is_operator_char(work(i:i))) then
            if (expect_operand) then
                select case (work(i:i))
                    case('+')
                        i = i + 1
                        cycle
                    case('-')
                        op = op_neg
                    case default
                        call loge('Unexpected operator "'//work(i:i)//'" in decision table expression "'//trim(work)//'".')
                        call pause_and_stop()
                end select
            else
                op = operator_to_code(work(i:i))
            end if
            call push_operator(op, op_stack, n_ops, expr)
            expect_operand = .true.
            i = i + 1
        else
            call loge('Unexpected character "'//work(i:i)//'" in decision table expression "'//trim(work)//'".')
            call pause_and_stop()
        end if
    end do

    if (expect_operand) then
        call loge('Decision table expression "'//trim(work)//'" ends with an operator.')
        call pause_and_stop()
    end if

    do while (n_ops > 0)
        if (op_stack(n_ops) == op_lparen) then
            call loge('Unclosed parenthesis in decision table expression "'//trim(work)//'".')
            call pause_and_stop()
        end if
        call append_operator_token(expr, op_stack(n_ops))
        n_ops = n_ops - 1
    end do
end subroutine compile_expression

subroutine append_number_token(expression, i, n, tokens)
    character(len=*), intent(in) :: expression
    integer, intent(inout) :: i
    integer, intent(in) :: n
    type(expr_token), allocatable, intent(inout) :: tokens(:)

    integer :: start, ios
    real(rk) :: value
    type(expr_token) :: token

    start = i
    call skip_number(expression, i, n)
    read(expression(start:i-1), *, iostat=ios) value
    if (ios /= 0) then
        call loge('Unable to parse numeric literal "'//trim(expression(start:i-1))//'" in decision table expression.')
        call pause_and_stop()
    end if

    token%kind = token_literal
    token%literal = value
    token%keyword_idx = 0
    token%op_code = 0
    call append_expr_token(tokens, token)
end subroutine append_number_token

subroutine append_keyword_token(tokens, keyword_idx)
    type(expr_token), allocatable, intent(inout) :: tokens(:)
    integer, intent(in) :: keyword_idx
    type(expr_token) :: token

    token%kind = token_keyword
    token%literal = 0._rk
    token%keyword_idx = keyword_idx
    token%op_code = 0
    call append_expr_token(tokens, token)
end subroutine append_keyword_token

subroutine append_operator_token(tokens, op_code)
    type(expr_token), allocatable, intent(inout) :: tokens(:)
    integer, intent(in) :: op_code
    type(expr_token) :: token

    token%kind = token_operator
    token%literal = 0._rk
    token%keyword_idx = 0
    token%op_code = op_code
    call append_expr_token(tokens, token)
end subroutine append_operator_token

subroutine append_expr_token(tokens, token)
    type(expr_token), allocatable, intent(inout) :: tokens(:)
    type(expr_token), intent(in) :: token
    type(expr_token), allocatable :: tmp(:)
    integer :: n

    n = 0
    if (allocated(tokens)) n = size(tokens)
    allocate(tmp(n+1))
    if (n > 0) tmp(1:n) = tokens
    tmp(n+1) = token
    call move_alloc(tmp, tokens)
end subroutine append_expr_token

subroutine append_compiled_expression(pool, expr, expr_start, expr_len)
    type(expr_token), allocatable, intent(inout) :: pool(:)
    type(expr_token), intent(in) :: expr(:)
    integer, intent(out) :: expr_start, expr_len

    type(expr_token), allocatable :: tmp(:)
    integer :: old_size

    if (size(expr) == 0) then
        call loge('Attempted to store an empty compiled decision table expression.')
        call pause_and_stop()
    end if

    old_size = 0
    if (allocated(pool)) old_size = size(pool)
    expr_start = old_size + 1
    expr_len = size(expr)

    allocate(tmp(old_size + expr_len))
    if (old_size > 0) tmp(1:old_size) = pool
    tmp(expr_start:expr_start+expr_len-1) = expr
    call move_alloc(tmp, pool)
end subroutine append_compiled_expression

subroutine push_operator(op, op_stack, n_ops, output)
    integer, intent(in) :: op
    integer, intent(inout) :: op_stack(:), n_ops
    type(expr_token), allocatable, intent(inout) :: output(:)

    do while (n_ops > 0 .and. op_stack(n_ops) /= op_lparen)
        if (should_pop_operator(op_stack(n_ops), op)) then
            call append_operator_token(output, op_stack(n_ops))
            n_ops = n_ops - 1
        else
            exit
        end if
    end do

    n_ops = n_ops + 1
    op_stack(n_ops) = op
end subroutine push_operator

subroutine close_parenthesis(expression, op_stack, n_ops, output)
    character(len=*), intent(in) :: expression
    integer, intent(inout) :: op_stack(:), n_ops
    type(expr_token), allocatable, intent(inout) :: output(:)
    logical :: found_open

    found_open = .false.
    do while (n_ops > 0)
        if (op_stack(n_ops) == op_lparen) then
            found_open = .true.
            n_ops = n_ops - 1
            exit
        end if
        call append_operator_token(output, op_stack(n_ops))
        n_ops = n_ops - 1
    end do

    if (.not. found_open) then
        call loge('Unmatched closing parenthesis in decision table expression "'//trim(expression)//'".')
        call pause_and_stop()
    end if
end subroutine close_parenthesis

logical function should_pop_operator(top_op, incoming_op) result(should_pop)
    integer, intent(in) :: top_op, incoming_op

    if (is_right_associative(incoming_op)) then
        should_pop = operator_precedence(incoming_op) < operator_precedence(top_op)
    else
        should_pop = operator_precedence(incoming_op) <= operator_precedence(top_op)
    end if
end function should_pop_operator

integer function operator_precedence(op) result(precedence)
    integer, intent(in) :: op

    select case (op)
        case(op_add, op_sub)
            precedence = 2
        case(op_mul, op_div)
            precedence = 3
        case(op_neg)
            precedence = 4
        case(op_pow)
            precedence = 5
        case default
            precedence = -1
    end select
end function operator_precedence

logical function is_right_associative(op) result(is_right)
    integer, intent(in) :: op

    is_right = (op == op_pow .or. op == op_neg)
end function is_right_associative

integer function operator_to_code(ch) result(op)
    character(len=1), intent(in) :: ch

    select case (ch)
        case('+')
            op = op_add
        case('-')
            op = op_sub
        case('*')
            op = op_mul
        case('/')
            op = op_div
        case('^')
            op = op_pow
        case default
            call loge('Unknown operator "'//ch//'" in decision table expression.')
            call pause_and_stop()
            op = 0
    end select
end function operator_to_code

real(rk) function evaluate_expression(expr, kword_values) result(value)
    type(expr_token), intent(in) :: expr(:)
    real(rk), intent(in) :: kword_values(:)

    real(rk), allocatable :: stack(:)
    real(rk) :: lhs, rhs
    integer :: i, n_stack

    value = 0._rk
    if (size(expr) == 0) then
        call loge('Attempted to evaluate an empty decision table expression.')
        call pause_and_stop()
    end if

    allocate(stack(size(expr)))
    n_stack = 0
    do i = 1, size(expr)
        select case (expr(i)%kind)
            case(token_literal)
                n_stack = n_stack + 1
                stack(n_stack) = expr(i)%literal
            case(token_keyword)
                if (expr(i)%keyword_idx < 1 .or. expr(i)%keyword_idx > size(kword_values)) then
                    call loge('Decision table expression references an invalid keyword index.')
                    call pause_and_stop()
                end if
                n_stack = n_stack + 1
                stack(n_stack) = kword_values(expr(i)%keyword_idx)
            case(token_operator)
                select case (expr(i)%op_code)
                    case(op_neg)
                        if (n_stack < 1) call malformed_compiled_expression()
                        stack(n_stack) = -stack(n_stack)
                    case(op_add, op_sub, op_mul, op_div, op_pow)
                        if (n_stack < 2) call malformed_compiled_expression()
                        rhs = stack(n_stack)
                        lhs = stack(n_stack-1)
                        n_stack = n_stack - 1
                        select case (expr(i)%op_code)
                            case(op_add)
                                stack(n_stack) = lhs + rhs
                            case(op_sub)
                                stack(n_stack) = lhs - rhs
                            case(op_mul)
                                stack(n_stack) = lhs * rhs
                            case(op_div)
                                if (rhs == 0._rk) then
                                    call loge('Division by zero in decision table expression.')
                                    call pause_and_stop()
                                end if
                                stack(n_stack) = lhs / rhs
                            case(op_pow)
                                stack(n_stack) = lhs ** rhs
                        end select
                    case default
                        call loge('Decision table expression contains an unknown compiled operator.')
                        call pause_and_stop()
                end select
            case default
                call loge('Decision table expression contains an unknown compiled token.')
                call pause_and_stop()
        end select
    end do

    if (n_stack /= 1) call malformed_compiled_expression()
    value = stack(1)
end function evaluate_expression

real(rk) function evaluate_expression_slice(expr_token_list, expr_start, expr_len, kword_values) result(value)
    type(expr_token), intent(in) :: expr_token_list(:)
    integer, intent(in) :: expr_start, expr_len
    real(rk), intent(in) :: kword_values(:)
    integer :: expr_end

    if (expr_start < 1 .or. expr_len < 1) then
        call loge('Decision table expression points to an empty compiled token range.')
        call pause_and_stop()
    end if

    expr_end = expr_start + expr_len - 1
    if (expr_end > size(expr_token_list)) then
        call loge('Decision table expression points outside the compiled token pool.')
        call pause_and_stop()
    end if

    value = evaluate_expression(expr_token_list(expr_start:expr_end), kword_values)
end function evaluate_expression_slice

subroutine malformed_compiled_expression()
    call loge('Malformed compiled decision table expression.')
    call pause_and_stop()
end subroutine malformed_compiled_expression

subroutine read_identifier(expression, i, n, keyword_name)
    character(len=*), intent(in) :: expression
    integer, intent(inout) :: i
    integer, intent(in) :: n
    character(len=32), intent(out) :: keyword_name
    integer :: start

    start = i
    i = i + 1
    do while (i <= n .and. is_identifier_char(expression(i:i)))
        i = i + 1
    end do

    if (i - start > len(keyword_name)) then
        call loge('Keyword "'//trim(expression(start:i-1))//'" is too long in decision table expression "'//trim(expression)//'".')
        call pause_and_stop()
    end if
    keyword_name = expression(start:i-1)
end subroutine read_identifier

logical function is_number_start(s, i, n) result(is_start)
    character(len=*), intent(in) :: s
    integer, intent(in) :: i, n

    is_start = is_digit(s(i:i)) .or. (s(i:i) == '.' .and. i < n .and. is_digit(s(i+1:i+1)))
end function is_number_start

subroutine skip_number(s, i, n)
    character(len=*), intent(in) :: s
    integer, intent(inout) :: i
    integer, intent(in) :: n
    integer :: exp_pos, exp_digit_start

    do while (i <= n .and. is_digit(s(i:i)))
        i = i + 1
    end do

    if (i <= n .and. s(i:i) == '.') then
        i = i + 1
        do while (i <= n .and. is_digit(s(i:i)))
            i = i + 1
        end do
    end if

    if (i <= n .and. (s(i:i) == 'e' .or. s(i:i) == 'E')) then
        exp_pos = i
        i = i + 1
        if (i <= n .and. (s(i:i) == '+' .or. s(i:i) == '-')) i = i + 1
        exp_digit_start = i
        do while (i <= n .and. is_digit(s(i:i)))
            i = i + 1
        end do
        if (i == exp_digit_start) i = exp_pos
    end if
end subroutine skip_number

logical function is_digit(ch) result(is_num)
    character(len=1), intent(in) :: ch
    integer :: code

    code = iachar(ch)
    is_num = (code >= iachar('0') .and. code <= iachar('9'))
end function is_digit

logical function is_identifier_start(ch) result(is_start)
    character(len=1), intent(in) :: ch
    integer :: code

    code = iachar(ch)
    is_start = (code >= iachar('a') .and. code <= iachar('z')) .or. &
             & (code >= iachar('A') .and. code <= iachar('Z')) .or. ch == '_'
end function is_identifier_start

logical function is_identifier_char(ch) result(is_ident)
    character(len=1), intent(in) :: ch

    is_ident = is_identifier_start(ch) .or. is_digit(ch)
end function is_identifier_char

logical function is_operator_char(ch) result(is_operator)
    character(len=1), intent(in) :: ch

    is_operator = (ch == '+' .or. ch == '-' .or. ch == '*' .or. ch == '/' .or. ch == '^')
end function is_operator_char

integer function sign_to_code(sign) result(code)
    character(len=*), intent(in) :: sign

    select case (trim(sign))
        case('<', '<<')
            code = sign_lt
        case('<=')
            code = sign_le
        case('>', '>>')
            code = sign_gt
        case('>=')
            code = sign_ge
        case('=', '==')
            code = sign_eq
        case('/=', '!=', '=/=', '<>')
            code = sign_ne
        case default
            call loge('Found an unknown sign ("'//trim(sign)//'") when interpreting decision table.')
            call pause_and_stop()
            code = 0
    end select
end function sign_to_code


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

    integer :: t, r, c, i
    integer(kind=8) :: timer_clock_start
    real(rk), allocatable :: kword_values(:)
    logical :: row_is_satisfied, cell_is_satisfied

    call timer_start(timer_clock_start)

    decision = .false.
    if (present(out1)) out1 = no_value
    if (present(out2)) out2 = no_value
    if (present(out3)) out3 = no_value

    ! find table
    t = findloc(dtbls%name, name, dim=1)
    if (t == 0) then
        call timer_stop_add(timer_clock_start, consult_decision_table_time_s)
        return
    end if

    associate(table => dtbls(t)) ! instead of creating a local copy, we look up the actual table in memory through an alias, increasing performance.
        allocate(kword_values(size(table%kwords)))

        ! resolve keywords used anywhere in this table
        call keywords_to_real_values(table%kwords(:)%name, kword_values, s_id=s_id, c_id=c_id, p_raw=p_raw, &
                                   & irr_method=irr_method, et_frac=et_frac, next_c_id=next_c_id            )

        ! evaluate rows
        do r = 1, size(table%cell, 1)
            row_is_satisfied = .true. ! initialize as true, leave the loop as soon as a condition is not satisfied

            do c = 1, size(table%cell, 2)
                cell_is_satisfied = .true.

                if (.not. table%cell(r,c)%dontcare) then
                    do i = 1, size(table%cell(r,c)%items)
                        cell_is_satisfied = compare_condition(arguments(c), kword_values, table%expr_token_list, &
                                                            & table%cell(r,c)%items(i))
                        if (.not. cell_is_satisfied) exit
                    end do
                end if

                if (.not. cell_is_satisfied) then
                    row_is_satisfied = .false.
                    exit ! skips to next row if any condition in this row is not satisfied
                end if
            end do

            if (row_is_satisfied) then
                decision = .true.
                if (is_control_cell(cell_n)) then
                    call logi('Performing action "'//trim(name)//'" ['//itoa(r)//']', date, cell_n)
                end if

                ! Evaluate outputs on demand
                if (present(out1) .and. table%out_expr%has1(r)) &
                    out1 = evaluate_expression_slice(table%expr_token_list, table%out_expr%start1(r), &
                                                   & table%out_expr%len1(r), kword_values)
                if (present(out2) .and. table%out_expr%has2(r)) &
                    out2 = evaluate_expression_slice(table%expr_token_list, table%out_expr%start2(r), &
                                                   & table%out_expr%len2(r), kword_values)
                if (present(out3) .and. table%out_expr%has3(r)) &
                    out3 = evaluate_expression_slice(table%expr_token_list, table%out_expr%start3(r), &
                                                   & table%out_expr%len3(r), kword_values)

                exit
            end if
        end do
    end associate

    call timer_stop_add(timer_clock_start, consult_decision_table_time_s)
end subroutine consult_decision_table

! Compares the value of "argument" (a column of the decision table) against "cond%value" (usually some kind of threshold)
! ("cond%value" can be either a numerical value or a keyword whose value needs to be looked up. It can also be a simple expression, e.g. kword1+30).
logical function compare_condition(argument, kwords_values, expr_token_list, cond) result(is_satisfied)
    real(rk), intent(in) :: argument
    real(rk), intent(in) :: kwords_values(:)
    type(expr_token), intent(in) :: expr_token_list(:)
    type(condition), intent(in) :: cond

    real(rk) :: num_value

    is_satisfied = .false.

    num_value = evaluate_expression_slice(expr_token_list, cond%expr_start, cond%expr_len, kwords_values)

    ! Compares the numeric value with the argument according to cond%sign
    select case (cond%sign_code)
        case(sign_lt)
            is_satisfied = (argument <  num_value)
        case(sign_le)
            is_satisfied = (argument <= num_value)
        case(sign_gt)
            is_satisfied = (argument >  num_value)
        case(sign_ge)
            is_satisfied = (argument >= num_value)
        case(sign_eq)
            is_satisfied = (argument == num_value)
        case(sign_ne)
            is_satisfied = (argument /= num_value)
        case default
            call loge('Found an unknown sign ("'//trim(cond%sign)//'")when interpreting decision table.')
            call pause_and_stop()
    end select

end function compare_condition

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
