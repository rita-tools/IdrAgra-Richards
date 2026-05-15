! Technical module used mainly by mod_decision_tables to parse and evaluate numerical expressions.
module mod_expression_parser
use mod_utility, only: rk, pause_and_stop, resize_1d_array, lower_case
use mod_logger, only: loge
implicit none
private
public :: expr_token, collect_expression_keywords, compile_expression, append_compiled_expression, evaluate_expression_slice, &
        & expression_is_present, sign_to_code, sign_lt, sign_le, sign_gt, sign_ge, sign_eq, sign_ne

integer, parameter :: token_literal = 1, token_keyword = 2, token_operator = 3
integer, parameter :: op_lparen = 0, op_add = 1, op_sub = 2, op_mul = 3, op_div = 4, op_pow = 5, op_neg = 6
integer, parameter :: sign_lt = 1, sign_le = 2, sign_gt = 3, sign_ge = 4, sign_eq = 5, sign_ne = 6

type :: expr_token
    integer :: kind
    real(rk) :: literal
    integer :: keyword_idx
    integer :: op_code
end type

contains

subroutine collect_expression_keywords(s, kwords_list)
    character(len=*), intent(in) :: s
    character(len=32), allocatable, intent(inout) :: kwords_list(:)
    integer :: i, n, start
    character(len=32) :: keyword_name
    character(len=:), allocatable :: t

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
            do
                if (i > n) exit
                if (.not. is_identifier_char(t(i:i))) exit
                i = i + 1
            end do
            if (i - start > len(keyword_name)) then
                call loge('Keyword "'//trim(t(start:i-1))//'" is too long in expression "'//trim(t)//'".')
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
end subroutine collect_expression_keywords

logical function expression_is_present(s) result(is_present)
    character(len=*), intent(in) :: s
    character(len=:), allocatable :: t

    t = trim(adjustl(s))
    is_present = (t /= '' .and. t /= '-' .and. t /= '~')
end function expression_is_present

subroutine compile_expression(expression, kwords_names, expr)
    character(len=*), intent(in) :: expression
    character(len=32), intent(in) :: kwords_names(:)
    type(expr_token), allocatable, intent(out) :: expr(:)

    integer, allocatable :: op_stack(:)
    integer :: i, n, n_ops, idx, op
    character(len=:), allocatable :: work
    character(len=32) :: keyword_name
    logical :: expect_operand

    work = trim(adjustl(expression))
    n = len_trim(work)
    if (n == 0) then
        call loge('Found an empty expression.')
        call pause_and_stop()
    end if

    if (allocated(expr)) deallocate(expr)
    allocate(expr(0))
    allocate(op_stack(max(1, n+1)))
    n_ops = 0
    op = 0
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
                call loge('Unknown keyword "'//trim(keyword_name)//'" in expression "'//trim(work)//'".')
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
                        call loge('Unexpected operator "'//work(i:i)//'" in expression "'//trim(work)//'".')
                        call pause_and_stop()
                end select
            else
                op = operator_to_code(work(i:i))
            end if
            call push_operator(op, op_stack, n_ops, expr)
            expect_operand = .true.
            i = i + 1
        else
            call loge('Unexpected character "'//work(i:i)//'" in expression "'//trim(work)//'".')
            call pause_and_stop()
        end if
    end do

    if (expect_operand) then
        call loge('Expression "'//trim(work)//'" ends with an operator.')
        call pause_and_stop()
    end if

    do while (n_ops > 0)
        if (op_stack(n_ops) == op_lparen) then
            call loge('Unclosed parenthesis in expression "'//trim(work)//'".')
            call pause_and_stop()
        end if
        call append_operator_token(expr, op_stack(n_ops))
        n_ops = n_ops - 1
    end do
end subroutine compile_expression

subroutine append_compiled_expression(pool, expr, expr_start, expr_len)
    type(expr_token), allocatable, intent(inout) :: pool(:)
    type(expr_token), intent(in) :: expr(:)
    integer, intent(out) :: expr_start, expr_len

    type(expr_token), allocatable :: tmp(:)
    integer :: old_size

    if (size(expr) == 0) then
        call loge('Attempted to store an empty compiled expression.')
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

real(rk) function evaluate_expression_slice(expr_token_list, expr_start, expr_len, kword_values) result(value)
    type(expr_token), intent(in) :: expr_token_list(:)
    integer, intent(in) :: expr_start, expr_len
    real(rk), intent(in) :: kword_values(:)
    integer :: expr_end

    if (expr_start < 1 .or. expr_len < 1) then
        call loge('Expression points to an empty compiled token range.')
        call pause_and_stop()
    end if

    expr_end = expr_start + expr_len - 1
    if (expr_end > size(expr_token_list)) then
        call loge('Expression points outside the compiled token pool.')
        call pause_and_stop()
    end if

    value = evaluate_expression(expr_token_list(expr_start:expr_end), kword_values)
end function evaluate_expression_slice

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
            call loge('Found an unknown comparison sign ("'//trim(sign)//'").')
            call pause_and_stop()
            code = 0
    end select
end function sign_to_code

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
        call loge('Unable to parse numeric literal "'//trim(expression(start:i-1))//'".')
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

subroutine push_operator(op, op_stack, n_ops, output)
    integer, intent(in) :: op
    integer, intent(inout) :: op_stack(:), n_ops
    type(expr_token), allocatable, intent(inout) :: output(:)

    do while (n_ops > 0)
        if (op_stack(n_ops) == op_lparen) exit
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
        call loge('Unmatched closing parenthesis in expression "'//trim(expression)//'".')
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
            call loge('Unknown operator "'//ch//'".')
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
        call loge('Attempted to evaluate an empty expression.')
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
                    call loge('Expression references an invalid keyword index.')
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
                                    call loge('Division by zero in expression.')
                                    call pause_and_stop()
                                end if
                                stack(n_stack) = lhs / rhs
                            case(op_pow)
                                stack(n_stack) = lhs ** rhs
                        end select
                    case default
                        call loge('Expression contains an unknown compiled operator.')
                        call pause_and_stop()
                end select
            case default
                call loge('Expression contains an unknown compiled token.')
                call pause_and_stop()
        end select
    end do

    if (n_stack /= 1) call malformed_compiled_expression()
    value = stack(1)
end function evaluate_expression

subroutine malformed_compiled_expression()
    call loge('Malformed compiled expression.')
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
    do
        if (i > n) exit
        if (.not. is_identifier_char(expression(i:i))) exit
        i = i + 1
    end do

    if (i - start > len(keyword_name)) then
        call loge('Keyword "'//trim(expression(start:i-1))//'" is too long in expression "'//trim(expression)//'".')
        call pause_and_stop()
    end if
    keyword_name = expression(start:i-1)
end subroutine read_identifier

logical function is_number_start(s, i, n) result(is_start)
    character(len=*), intent(in) :: s
    integer, intent(in) :: i, n

    if (i < 1 .or. i > n) then
        is_start = .false.
    else if (is_digit(s(i:i))) then
        is_start = .true.
    else if (s(i:i) == '.' .and. i < n) then
        is_start = is_digit(s(i+1:i+1))
    else
        is_start = .false.
    end if
end function is_number_start

subroutine skip_number(s, i, n)
    character(len=*), intent(in) :: s
    integer, intent(inout) :: i
    integer, intent(in) :: n
    integer :: exp_pos, exp_digit_start

    do
        if (i > n) exit
        if (.not. is_digit(s(i:i))) exit
        i = i + 1
    end do

    if (i <= n) then
        if (s(i:i) == '.') then
            i = i + 1
            do
                if (i > n) exit
                if (.not. is_digit(s(i:i))) exit
                i = i + 1
            end do
        end if
    end if

    if (i <= n) then
        if (s(i:i) == 'e' .or. s(i:i) == 'E') then
            exp_pos = i
            i = i + 1
            if (i <= n) then
                if (s(i:i) == '+' .or. s(i:i) == '-') i = i + 1
            end if
            exp_digit_start = i
            do
                if (i > n) exit
                if (.not. is_digit(s(i:i))) exit
                i = i + 1
            end do
            if (i == exp_digit_start) i = exp_pos
        end if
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

integer function find_key(keys, search_key) result(out_key)
    character(len=*), intent(in) :: keys(:)
    character(len=*), intent(in) :: search_key
    integer :: i

    out_key = 0
    do i = 1, size(keys)
        if (trim(lower_case(keys(i))) == trim(lower_case(search_key))) then
            out_key = i
            return
        end if
    end do
end function find_key

end module mod_expression_parser
