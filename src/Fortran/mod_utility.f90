module mod_utility
use, intrinsic :: iso_c_binding, only: c_double
use, intrinsic :: iso_fortran_env, only: real32, real64, real128, iostat_eor
use mod_technical, only: delimiter, wait_for_input
use mod_logger, only: loge, logw, logi
implicit none
private

public :: rk, no_value, no_value_i, itop, ftop, proportion, add_padding, get_moving_mean, cumsum, resize_1d_array,          &
        & fillMissingK, fillMissingL, replace_char, replace_str, remove_rep_char, mean, split_string, lower_case, pi,       &
        & split_into_tokens, parse_input_line, count_string_elements, splice_real, ftoa, itoa, btoa, add_to_array,          &
        & pad_2d, pause_and_stop, open_input_file, clean_whitespace, assign_value, get_sim_duration, solve_simple_math,     &
        & split_txt_columns, move_back_one_line, parse_sign_and_value, trim_array, upper_case, append_str, append_real,     &
        & parse_by_quotes, build_string_array, check_optional_flag, array_to_string, import_time_series, tiny_rk, positive, &
        & percent_string, path_to_sibiling_file, read_full_line

! rk: real kind. Precision is switched here (it can't be modified at runtime)
!integer, parameter :: rk = real32 ! former 'kind(1.0)'
integer, parameter :: rk = c_double ! former 'kind(1.0D0)'
!integer, parameter :: rk = real128

real(rk), parameter :: no_value = -9999._rk ! useful in merge() statements when arguments "must be the same type and kind"
integer, parameter :: no_value_i = -9999
real(rk), parameter :: pi = acos(-1._rk)
real(rk), parameter :: tiny_rk = tiny(1._rk) * 10000._rk ! Arbitrarily small positive number of the rk kind, used to avoid division by zero
                                                         ! (Simply using tiny(1._rk) can cause overflow, e.g. 100/tiny(1._rk) gives an overflow error (it produces a number larger than huge(1._rk). By using 10000 we are safe up to 10000/tiny(1._rk))

! Ensures the value is a positive number. Replaces it with tiny if it's zero or negative. Useful to avoid division by zero.
interface positive
    module procedure positive_real_scalar, positive_real_array
end interface

interface add_padding
    module procedure add_padding_int, add_padding_real
end interface

interface pad_2d
    module procedure pad_2d_int, pad_2d_real, pad_2d_bool
end interface

interface assign_value
    module procedure assign_value_int, assign_value_real, assign_value_bool
end interface

interface resize_1d_array
    module procedure resize_1d_array_real, resize_1d_array_string, resize_1d_array_int
end interface

interface lower_case
    module procedure lower_case_scalar, lower_case_array
end interface

interface array_to_string
    module procedure array_to_string_int, array_to_string_real, array_to_string_string
end interface

interface add_to_array
    module procedure add_int_to_array, add_real_to_array, add_string_to_array, add_bool_to_array
end interface

contains

pure function positive_real_scalar(x) result(r)
    real(rk), intent(in) :: x
    real(rk) :: r
    r = max(x, tiny_rk)
end function positive_real_scalar

pure function positive_real_array(x) result(r)
    real(rk), intent(in) :: x(:)
    real(rk) :: r(size(x))
    integer :: i
    do i = 1, size(x)
        r(i) = max(x(i), tiny_rk)
    end do
end function positive_real_array

! integer (I) to string (A) conversion
pure function itoa(value) result(string)
    integer, intent(in) :: value
    character(len=:), allocatable :: string
    character(len=32) :: dummy
    write(dummy, '(I0)') value
    string = trim(adjustl(dummy))
end function itoa

! integer (I) to pretty string (P) conversion - like itoa, but also adds spaces for handy console printing
pure function itop(value) result(string)
    integer, intent(in) :: value
    character(len=:), allocatable :: string
    character(len=32) :: dummy
    write(dummy, '(I0)') value
    string = ' ' // trim(adjustl(dummy)) // ' '
end function itop

! real (F) to string (A) conversion
pure function ftoa(value) result(string)
    real(rk), intent(in) :: value
    character(len=:), allocatable :: string
    string = compact_real_string(value)
end function ftoa

! real (F) to pretty string (P) conversion - like ftoa, but also adds spaces for handy console printing
pure function ftop(value) result(string)
    real(rk), intent(in) :: value
    character(len=:), allocatable :: string
    string = ' ' // compact_real_string(value) // ' '
end function ftop

! logical (B) to string (A) conversion
pure function btoa(value) result(string)
    logical, intent(in) :: value
    character(len=:), allocatable :: string
    if (value) then
        string = 'true'
    else
        string = 'false'
    end if
end function btoa

pure function upper_case(str) result(out)
    character(len=*), intent(in) :: str
    character(len=len(str)) :: out
    integer :: i, ia
    do i = 1, len(str)
        ia = iachar(str(i:i))
        if (ia >= iachar('a') .and. ia <= iachar('z')) then
            out(i:i) = achar(ia - 32)
        else
            out(i:i) = str(i:i)
        end if
    end do
end function upper_case

pure function lower_case_scalar(str) result(out)
    character(len=*), intent(in) :: str
    character(len=len(str)) :: out
    integer :: i, ia
    do i = 1, len(str)
        ia = iachar(str(i:i))
        if (ia >= iachar('A') .and. ia <= iachar('Z')) then
            out(i:i) = achar(ia + 32)
        else
            out(i:i) = str(i:i)
        end if
    end do
end function lower_case_scalar

pure function lower_case_array(str_array) result(out_array)
    character(len=*), intent(in) :: str_array(:)
    character(len=len(str_array(1))), allocatable :: out_array(:)
    integer :: i
    allocate(character(len=len(str_array(1))) :: out_array(size(str_array)))
    do i = 1, size(str_array)
        out_array(i) = lower_case(str_array(i))
    end do
end function lower_case_array

! c = a /(a + b)
pure function proportion(a, b) result(c)
    real(rk), intent(in) :: a, b
    real(rk) :: c, tot
    tot = a + b
    if (tot == 0) then
        c = 0 ! avoids x/0 errors
    else
        c = a / tot
    end if
end function proportion

! from cropcoeff_v4
pure function get_moving_mean(values, width) result(mov_mean)
    ! n = number of values before and after the target
    real(rk), intent(in) :: values(:)
    integer, intent(in) :: width
    real(rk) ::  mov_mean(size(values))
    real(rk), allocatable :: aTemp(:), tailCount(:), diff(:), aMeanTemp(:)
    integer :: newLen, origLen, i

    ! add tails
    origLen = size(values, dim=1)

    newLen = width + origLen + width

    allocate(aTemp(newLen), tailCount(newLen), diff(newLen),aMeanTemp(newLen))

    aTemp = 0.
    aTemp(1+width:newLen-width) = values

    tailCount = 0.
    tailCount(1+width:newLen-width) = 1.

    aMeanTemp = 0.

    do i= 1+width, newLen-width
        aMeanTemp(i) = sum(aTemp(i-width:i+width))/sum(tailCount(i-width:i+width))
    end do

    mov_mean = aMeanTemp(1+width:newLen-width)
end function

pure function cumsum(a) result (r)
    real(rk), intent(in) :: a(:)
    real(rk) :: r(size(a))
    integer :: i
    r(:) = [(sum(a(1:i)), i=1, size(a))]
end function cumsum

! Reads one complete formatted record, growing LINE as needed.
subroutine read_full_line(unit, line, ios)
    integer, intent(in) :: unit
    character(len=:), allocatable, intent(out) :: line
    integer, intent(out) :: ios

    integer, parameter :: chunk_len = 65536
    character(len=chunk_len) :: chunk
    character(len=:), allocatable :: buffer
    integer :: chunk_size, read_ios, used, needed

    allocate(character(len=chunk_len) :: buffer)
    used = 0
    do
        read(unit, '(A)', advance='NO', size=chunk_size, iostat=read_ios) chunk
        if (chunk_size > 0) then
            needed = used + chunk_size
            if (needed > len(buffer)) call grow_line_buffer(buffer, max(needed, 2 * len(buffer)))
            buffer(used + 1:needed) = chunk(:chunk_size)
            used = needed
        end if

        if (read_ios == iostat_eor) then ! End of record reached
            ios = 0
            exit
        else if (read_ios == 0) then
            cycle
        else
            ios = read_ios
            exit
        end if
    end do

    if (used > 0) then
        line = buffer(:used)
    else
        line = ''
    end if

contains

    subroutine grow_line_buffer(buffer, new_len)
        character(len=:), allocatable, intent(inout) :: buffer
        integer, intent(in) :: new_len

        character(len=:), allocatable :: bigger

        allocate(character(len=new_len) :: bigger)
        bigger(:len(buffer)) = buffer
        call move_alloc(bigger, buffer)
    end subroutine grow_line_buffer
end subroutine read_full_line

! Reads a dated daily time-series file with two header lines and one ISO date column followed by n_series values.
! todo: eventually turn this into a subroutine that fills an existing (passed) array instead of returning a new one. Good for performance + safety.
function import_time_series(sim_length, n_series, path, file_name, is_reckless, expected_dates, fill_missing_cells) result(ts)
    integer, intent(in) :: sim_length, n_series
    character(len=*), intent(in) :: path, file_name
    logical, intent(in) :: is_reckless
    character(len=*), intent(in) :: expected_dates(:)
    logical, intent(in), optional :: fill_missing_cells
    real(rk), allocatable :: ts(:,:)

    integer :: unit, ios, d, data_row, i, n_tokens, n_values
    character(len=512) :: full_path
    character(len=:), allocatable :: line
    character(len=32) :: row_date
    character(len=128), allocatable :: tokens(:)
    real(rk), allocatable :: row_values(:)
    logical :: repeat_last, warned_missing_cols, warned_extra_cols, parsed_fast

    full_path = trim(path)//trim(file_name)
    repeat_last = .false.
    if (present(fill_missing_cells)) repeat_last = fill_missing_cells
    warned_missing_cols = .false.
    warned_extra_cols = .false.

    if (size(expected_dates) < sim_length) then
        call loge('Internal error: fewer expected dates than daily rows requested while reading '//trim(full_path)//'.')
        call pause_and_stop
    end if

    call open_input_file(full_path, is_reckless, unit)
    allocate(ts(n_series, sim_length))
    allocate(row_values(n_series))
    allocate(tokens(n_series + 2))
    ts = no_value

    d = 0
    data_row = 0
    do while (d < sim_length)
        call read_full_line(unit, line, ios)
        if (ios /= 0) then
            if (d == 0) then
                call loge('Time-series file '//trim(full_path)//' does not contain the simulation start date '//&
                        & trim(expected_dates(1))//'.')
            else
                call loge('Unexpectedly reached the end of file "'//trim(full_path)//'" after reading '//itoa(d)//&
                        & ' simulation rows. Check that it covers the entire simulation period (expected entries: '//&
                        & itoa(sim_length)//').')
            end if
            call pause_and_stop
        end if
        data_row = data_row + 1

        row_date = first_token(line, len(row_date))
        if (row_date == '') cycle
        if (.not. is_date_token(row_date)) then
            call loge('Time-series file '//trim(full_path)//' must have an ISO date (yyyy-mm-dd) in the first column. '&
                     &'Found "'//trim(row_date)//'" at data row '//itoa(data_row)//'.')
            call pause_and_stop
        end if

        if (d == 0) then
            if (trim(row_date) < trim(expected_dates(1))) cycle ! Skips leading rows until simulation start date is found
            if (trim(row_date) > trim(expected_dates(1))) then
                call loge('Time-series file '//trim(full_path)//' starts its usable data at '//trim(row_date)//&
                        ', but expected simulation start date '//trim(expected_dates(1))//'.')
                call pause_and_stop
            end if
        end if

        parsed_fast = .not. repeat_last .and. parse_time_series_row_fast(line, row_date, row_values)
        if (parsed_fast) then
            n_values = n_series
            n_tokens = n_series + 1
            if (.not. warned_extra_cols .and. has_more_than_n_tokens(line, n_series + 1)) then
                call logw('Time-series file '//trim(full_path)//' has more value columns than expected. Extra columns &
                         &will be ignored. Note that cells are matched to columns based on their order, NOT on header name!')
                warned_extra_cols = .true.
            end if
        else
            tokens = ''
            call split_into_tokens(line, tokens, n_tokens)
            if (n_tokens == 0) cycle
            row_date = tokens(1)(1:min(len(row_date), len_trim(tokens(1))))
            row_date = adjustl(row_date)
            n_values = n_tokens - 1
        end if

        if (n_values < n_series) then
            if (repeat_last .and. n_values > 0) then
                if (.not. warned_missing_cols) then
                    call logw('Time-series file '//trim(full_path)//' has fewer value columns than simulation cells. &
                            &Missing cells will reuse the last available column.')
                    warned_missing_cols = .true.
                end if
            else
                call loge('Time-series file '//trim(full_path)//' has '//itoa(n_values)//' value columns at data row '//&
                        & itoa(data_row)//', but expected '//itoa(n_series)//'.')
                call pause_and_stop
            end if
        else if (n_values > n_series .or. n_tokens == size(tokens)) then
            if (.not. warned_extra_cols) then
                call logw('Time-series file '//trim(full_path)//' has more value columns than expected. Extra columns &
                         &will be ignored. Note that cells are matched to columns based on their order, NOT on header name!')
                warned_extra_cols = .true.
            end if
        end if

        d = d + 1
        if (trim(row_date) /= trim(expected_dates(d))) then
            call loge('Time-series file '//trim(full_path)//' has date '//trim(row_date)//' at data row '//itoa(data_row)//&
                    ', but expected '//trim(expected_dates(d))//'.')
            call pause_and_stop
        end if

        if (.not. parsed_fast) then
            do i = 1, min(n_values, n_series)
                call assign_value(tokens(i + 1), row_values(i))
            end do
        end if
        if (n_values < n_series) row_values(n_values + 1:n_series) = row_values(n_values)
        ts(:, d) = row_values
    end do

    close(unit)
end function import_time_series

function first_token(line, max_len) result(token)
    character(len=*), intent(in) :: line
    integer, intent(in) :: max_len
    character(len=max_len) :: token

    integer :: first, last, llen

    token = ''
    llen = len_trim(line)
    first = 1
    do while (first <= llen .and. is_token_separator(line(first:first)))
        first = first + 1
    end do
    if (first > llen) return

    last = first
    do while (last <= llen .and. .not. is_token_separator(line(last:last)))
        last = last + 1
    end do

    token = line(first:min(last - 1, first + max_len - 1))
end function first_token

function parse_time_series_row_fast(line, row_date, row_values) result(parsed)
    character(len=*), intent(in) :: line
    character(len=*), intent(out) :: row_date
    real(rk), intent(out) :: row_values(:)
    logical :: parsed

    integer :: ios

    row_date = ''
    parsed = .false.
    if (index(line, '*') > 0) return

    read(line, *, iostat=ios) row_date, row_values
    parsed = ios == 0
end function parse_time_series_row_fast

function has_more_than_n_tokens(line, token_limit) result(has_more)
    character(len=*), intent(in) :: line
    integer, intent(in) :: token_limit
    logical :: has_more

    integer :: p, ntok, llen

    has_more = .false.
    llen = len_trim(line)
    p = 1
    ntok = 0
    do
        do while (p <= llen .and. is_token_separator(line(p:p)))
            p = p + 1
        end do
        if (p > llen) exit

        ntok = ntok + 1
        if (ntok > token_limit) then
            has_more = .true.
            return
        end if

        do while (p <= llen .and. .not. is_token_separator(line(p:p)))
            p = p + 1
        end do
    end do
end function has_more_than_n_tokens

pure function is_date_token(token) result(is_date)
    character(len=*), intent(in) :: token
    logical :: is_date
    integer :: i

    is_date = len_trim(token) == 10
    if (.not. is_date) return
    is_date = token(5:5) == '-' .and. token(8:8) == '-'
    if (.not. is_date) return

    do i = 1, 10
        if (i == 5 .or. i == 8) cycle
        is_date = token(i:i) >= '0' .and. token(i:i) <= '9'
        if (.not. is_date) return
    end do
end function is_date_token

! From cropcoeff_v4
subroutine resize_1d_array_real(array, new_size)
    real(rk), intent(inout), allocatable :: array(:)
    integer, intent(in) :: new_size
    real(rk), dimension(new_size) :: dummy
    integer :: i

    do i=1,new_size
        dummy(i) = array(i)
    end do

    deallocate(array)
    allocate(array(new_size))
    array = dummy
end subroutine resize_1d_array_real

subroutine resize_1d_array_int(array, new_size)
    integer, intent(inout), allocatable :: array(:)
    integer, intent(in) :: new_size
    integer :: dummy(new_size)
    integer :: i, old_size

    old_size = size(array)
    do i=1,min(new_size, old_size)
        dummy(i) = array(i)
    end do
    do i=old_size+1,new_size
        dummy(i) = no_value_i
    end do

    deallocate(array)
    allocate(array(new_size))
    array = dummy
end subroutine resize_1d_array_int

subroutine resize_1d_array_string(array, new_size)
    character(len=*), intent(inout), allocatable :: array(:)
    integer, intent(in) :: new_size
    character(len=len(array(1))) :: dummy(new_size)
    integer :: i, old_size

    old_size = size(array)
    do i=1,min(new_size, old_size)
        dummy(i) = array(i)
    end do
    do i=old_size+1,new_size
        dummy(i) = ''
    end do

    deallocate(array)
    allocate(array(new_size))
    array = dummy
end subroutine resize_1d_array_string

! From cropCoeff v4.
pure function fillMissingK(y) result (r)
    real(rk), intent(in) :: y(:)
    real(rk) :: r(size(y))
    integer, allocatable :: idx(:)
    integer :: i, eIdx, sIdx
    integer :: n
    n = size(y)
    r = y

    ! fill nan with constant value
    idx = pack([(i,i=1,n)],y /= no_value,[(0,i=1,n)])
    do i=1,size(idx)-1
        sIdx =idx(i)
        if (sIdx == 0) then
            exit
        end if
        eIdx = idx(i+1)
        ! note that eIdx element will be overwritten the next cycle
        r(sIdx:eIdx-1) = y(sIdx)
        !r(sIdx:eIdx) = y(sIdx)
    end do
end function

! From cropCoeff v4.
pure function fillMissingL(y,x) result (r)
    real(rk), intent(in) :: y(:)
    real(rk), optional, intent(in) :: x(:)
    real(rk) :: r(size(y))
    integer, allocatable :: idx(:)
    real(rk), allocatable :: xi(:)
    real(rk) :: m,q
    integer :: i, j, nElem, eIdx, sIdx
    integer :: n
    n = size(y)
    r = y

    allocate(xi(n))
    if(present(x)) then
        xi = x(1:n)
    else
        xi=1.
        xi = cumsum(xi)
    end if

    ! fill nan with linear interpolation
    idx = pack([(i,i=1,n)],y /= no_value,[(0,i=1,n)])
    do i=1,size(idx)-1
        sIdx =idx(i)
        if (sIdx == 0) then
            exit
        end if
        eIdx = idx(i+1)
        if (eIdx == 0) then
            exit
        end if
        nElem = eIdx-sIdx
        if (xi(eIdx)/=xi(sIdx)) then
            m = (y(eIdx)-y(sIdx))/(xi(eIdx)-xi(sIdx))
        else
            m = 0.
        end if

        q = y(sIdx)-m*xi(sIdx)

        if (nElem > 1) then
            do j=1,nElem-1
                r(sIdx+j) = m*xi(sIdx+j)+q
            end do
        end if
    end do
end function

! Replaces all occurrences of find_char with repl_char in a string
pure subroutine replace_char(str, find_char, repl_char)
    character(len=*), intent(inout) :: str
    character(len=1), intent(in)    :: find_char, repl_char
    integer :: i

    do i = 1, len(str)
        if (str(i:i) == find_char) str(i:i) = repl_char
    end do
end subroutine replace_char

! Replaces all occurrences of text with repl in a string
pure function replace_str(str, find_text, repl_text) result(out_str)
    character(len=*), intent(in) :: str, find_text, repl_text
    character(len=:), allocatable :: out_str
    integer :: i, nt, nr
    character(len=len(str)+100) :: temp_str  ! buffer with extra space

    if (find_text == repl_text) then
        out_str = str
        return
    end if

    temp_str = str
    nt = len_trim(find_text)
    nr = len_trim(repl_text)

    do
        i = index(temp_str, find_text(:nt))
        if (i == 0) exit
        temp_str = temp_str(:i-1) // repl_text(:nr) // temp_str(i+nt:)
    end do

    out_str = trim(temp_str)
end function replace_str

pure function remove_rep_char(word, rep_char) result(out)
  character(len=*), intent(in) :: word
  character(len=1), intent(in) :: rep_char
  character(len=:), allocatable :: out
  character(len=len(word)) :: buf
  integer :: i, j, n
  character(len=1) :: prev

  buf  = ''
  prev = char(0)
  j = 0
  n = len_trim(word)

  do i = 1, n
     if (.not.(word(i:i) == rep_char .and. prev == rep_char)) then
        j = j + 1
        buf(j:j) = word(i:i)
     end if
     prev = word(i:i)
  end do

  allocate(character(len=j) :: out)
  if (j > 0) out = buf(:j)
end function

pure function mean(a) result (r)
    real(rk), intent(in) :: a(:)
    real(rk) :: r

    r = sum(a)/(max(1,size(a)))
end function mean

subroutine split_string(in_string, separator, first_part, second_part)
  character(len=*), intent(in)  :: in_string, separator
  character(len=*), intent(out) :: first_part, second_part
  character(len=:), allocatable :: s, sep
  integer :: p, l

  s   = trim(in_string)
  sep = trim(separator)
  l   = len(sep)

  if (l == 0) then
    call logw('Subroutine "split_string" did not receive a separator. The second part of the output will be empty.')
     first_part = s; second_part = ''; return
  end if

  p = index(s, sep)
  if (p > 0) then
     first_part  = trim(adjustl(s(:p-1)))
     second_part = trim(adjustl(s(p+l:)))
  else
     first_part = s
     second_part = ''
  end if
end subroutine

! Splits a whitespace-separated line into individual tokens
subroutine split_into_tokens(line, tokens, nfields)
    character(len=*), intent(in) :: line
    character(len=*), intent(out) :: tokens(:) ! not allocatable: requires the calling subroutine to have allocated the actual array beforehand
    integer, intent(out) :: nfields

    integer :: p1, p2, ntok, llen

    if (size(tokens) == 0) then
        nfields = 0
        return
    end if

    llen = len_trim(line)
    ntok = 0
    p1 = 1
    do
        ! Skip leading whitespace and non-printable separators
        do while (p1 <= llen .and. is_token_separator(line(p1:p1)))
            p1 = p1 + 1
        end do
        if (p1 > llen) exit

        p2 = p1
        do while (p2 <= llen .and. .not. is_token_separator(line(p2:p2)))
            p2 = p2 + 1
        end do

        ntok = ntok + 1
        tokens(ntok) = line(p1:p2-1)
        if (ntok >= size(tokens)) exit
        p1 = p2
    end do
    nfields = ntok
end subroutine split_into_tokens

pure function is_token_separator(ch) result(is_separator)
    character(len=1), intent(in) :: ch
    logical :: is_separator
    integer :: c

    c = iachar(ch)
    is_separator = (ch == ' ') .or. (c < 32) .or. (c > 126)
end function is_token_separator

subroutine assign_value_real(token, destination)
    character(*), intent(in) :: token
    real(rk), intent(out) :: destination
    integer :: ios

    if (trim(token) == '*') then
        destination = no_value
    else
        read(token, *, iostat=ios) destination
        if (ios /= 0) then
            call logw('Trying to read "'//trim(token)//'" as a real number, which it is not.'&
                     &//ftop(no_value)//'will be used instead')
            destination = no_value
        end if
    end if
end subroutine assign_value_real

subroutine assign_value_int(token, destination)
    character(*), intent(in) :: token
    integer, intent(out) :: destination
    integer :: ios

    if (trim(token) == '*') then
        destination = no_value_i
    else
        read(token, *, iostat=ios) destination
        if (ios /= 0) then
            call logw('Trying to read "'//trim(token)//'" as an integer, which it is not.'&
                     &//itop(no_value_i)//'will be used instead')
            destination = no_value
        end if
    end if
end subroutine assign_value_int

subroutine assign_value_bool(token, destination)
    character(*), intent(in) :: token
    logical, intent(out) :: destination
    integer :: ios

    if (token(1:1) == '*') then
        destination = .false.
    else
        read(token, *, iostat=ios) destination
        if (ios /= 0) then
            if (token(1:1) == '0' .and. token(2:2) == ' ' .or. token(1:1) == 'F') then
                destination = .false.
                return
            else if (token(1:1) == '1' .and. token(2:2) == ' ' .or. token(1:1) == 'T') then
                destination = .true.
                return
            end if
            call logw('Trying to read "'//trim(token),'" as a logical value, which it is not. "False" will be used instead')
            destination = .false.
        end if
    end if
end subroutine assign_value_bool

! Extracts label, value and comment from a line structured as "lab = val # comment"
! Correctly deals with spaces and tabs, as well as lines that are blank, comment-only or without comment.
 subroutine parse_input_line(line, lab, val, comment)
    character(len=*), intent(in) :: line
    character(len=*), intent(out) :: lab, val, comment

    character(len=:), allocatable :: string
    integer :: split
    lab = ''; val = ''; comment = ''
    string = line
    call clean_whitespace(string)

    ! Skips line if it's empty
    if (string == '') return

    ! Separates trailing comments (if any)
    split = scan(string, '#')
    if (split /= 0) then
        comment = string(split+1:)
        string = string(1:split-1) ! todo: or 1:split?
    end if
    string = trim(string)
    if (string == '') return

    ! Splits the remaining part into label and val
    split = scan(string, '=')
    if (split /= 0) then
        lab = string(1:split-1)
        val = adjustl(string(split+1:))
    else
        lab = lower_case(adjustl(string)) ! If the line is not a comment but "=" is not found, puts it into "label"
        comment = trim(adjustl(comment))
        return
    end if

    ! clean up strings
    comment = trim(adjustl(comment))
    lab = lower_case(trim(adjustl(lab)))
    val = trim(adjustl(val))

end subroutine parse_input_line

pure subroutine clean_whitespace(string)
    character(len=*), intent(inout) :: string
    integer :: i, c

    ! Replaces all tabs and non-breaking spaces with normal spaces
!    call replace_char(string, char(9),   ' ')
!    call replace_char(string, char(160), ' ')
!    call replace_char(string, char(194), ' ')

    ! Carriage return and new line characters
!    call replace_char(string, char(13), ' ')
!    call replace_char(string, char(10), ' ')

    ! More extreme version: removes all non-printable ascii characters: <32 and >126
    do i = 1, len(string)
        c = iachar(string(i:i))
        if (c < 32 .or. c > 126) string(i:i) = ' '
    end do

    ! Now removes extra spaces
    string = remove_rep_char(string, ' ')

    ! Removes leading and trailing normal spaces
    string = adjustl(string)

end subroutine clean_whitespace

subroutine count_string_elements(str, n)
    character(len=*), intent(in) :: str
    integer, intent(out) :: n
    character(len=len(str)) :: temp
    integer :: i, last

    temp = str

    ! Replace commas and tabs with spaces
    call replace_char(temp, char(9), ' ')
    call replace_char(temp, ',', ' ')

    ! Count elements
    n = 0
    last = len_trim(temp)
    i = 1
    do while (i <= last)
        ! Skip leading spaces
        do while (i <= last .and. temp(i:i) == ' ')
            i = i + 1
        end do
        if (i > last) exit
        n = n + 1
        ! Skip to next space
        do while (i <= last .and. temp(i:i) /= ' ')
            i = i + 1
        end do
    end do
end subroutine count_string_elements

! e.g. add_padding([2,3,4,5], 2) returns [2,3,2,3,4,5,4,5] (or [2,3,2,3,4,5] if left_only)
pure function add_padding_int(og_array, window, left_only) result (new_array)
    integer, intent(in) :: og_array(:)
    Integer, intent(in) :: window
    logical, intent(in), optional :: left_only
    integer, allocatable :: new_array(:)
    integer :: og_size, new_size, win

    ! Verbose workaround, needed because fortran does not perform short-circuit evaluation
    ! i.e. "if (present(left_only) .and. left_only)" returns a segmentation fault if left_only is not present
    logical :: only_left
    only_left = .false.
    if (present(left_only)) then
        if (left_only) only_left = .true.
    end if

    ! init new array
    og_size = size(og_array) ! Consider using ubound(og_array, 1) for compatibility with 0-indexed arrays
    win = window ! window can't be modified due to intent(in); win can.
    if (og_size < win) win = og_size

    if (only_left) then
        new_size = win + og_size
        allocate(new_array(new_size))
        new_array(1:win) = og_array(1:win)
        new_array(win+1:new_size) = og_array(:)
    else
        new_size = win + og_size + win
        allocate(new_array(new_size))
        new_array(1:win) = og_array(1:win)
        new_array(new_size - win + 1 : new_size) = og_array(og_size - win + 1 : og_size)
        new_array(win + 1 : new_size - win) = og_array(:)
    end if
end function
! Equivalent to the above function, but for real numbers. Called through the "add_padding" interface.
pure function add_padding_real(og_array, window, left_only) result (new_array)
    real(rk), intent(in) :: og_array(:)
    Integer, intent(in) :: window
    logical, intent(in), optional :: left_only
    real(rk), allocatable :: new_array(:)
    integer :: og_size, new_size, win

    ! Verbose workaround, needed because fortran does not perform short-circuit evaluation
    ! i.e. "if (present(left_only) .and. left_only)" returns a segmentation fault if left_only is not present
    logical :: only_left
    only_left = .false.
    if (present(left_only)) then
        if (left_only) only_left = .true.
    end if

    ! init new array
    og_size = size(og_array) ! Consider using ubound(og_array, 1) for compatibility with 0-indexed arrays
    win = window ! window can't be modified due to intent(in); win can.
    if (og_size < win) win = og_size

    if (only_left) then
        new_size = win + og_size
        allocate(new_array(new_size))
        new_array(1:win) = og_array(1:win)
        new_array(win+1:new_size) = og_array(:)
    else
        new_size = win + og_size + win
        allocate(new_array(new_size))
        new_array(1:win) = og_array(1:win)
        new_array(new_size - win + 1 : new_size) = og_array(og_size - win + 1 : og_size)
        new_array(win + 1 : new_size - win) = og_array(:)
    end if
end function

subroutine pad_2d_real(arr, window)
    real(rk), allocatable, intent(inout) :: arr(:,:)
    integer, intent(in) :: window
    real(rk), allocatable :: newarr(:,:)
    integer :: lb1, ub1, lb2, ub2, data_len, new_ub2, k, src_day, dest_day

    ! --- basic checks ---
    if (.not. allocated(arr)) then
        call loge('pad_2d_real: array not allocated!')
        return
    end if
    if (window <= 0) then
        call logw('pad_2d_real: non-positive warmup window!')
        return
    end if

    ! --- bounds and sizes ---
    lb1 = lbound(arr, 1); ub1 = ubound(arr, 1)
    lb2 = lbound(arr, 2); ub2 = ubound(arr, 2)

    data_len = ub2 - lb2 + 1
    if (data_len <= 0) then
        call logw('pad_2d_real: no data days to pad. The array is empty?')
        return
    end if

    if (window > data_len .and. mod(window, data_len) /= 0) then
        call logw('pad_2d_real: warmup window (' // itoa(window) // ') is not a multiple of ' &
                 // itoa(data_len)    // ' days; last repetition will be partial.')
    end if

    ! --- allocate output: warmup + original data ---

    new_ub2 = lb2 + window + data_len - 1
    allocate(newarr(lb1:ub1, lb2:new_ub2))

    ! --- 1) warmup section: cycle through original days ---
    do k = 0, window - 1
        src_day  = lb2 + mod(k, data_len)          ! cycles over lb2..ub2
        dest_day = lb2 + k                         ! warmup = first warmup_len days
        newarr(:, dest_day) = arr(:, src_day)
    end do

    ! --- 2) append original data once ---
    newarr(:, lb2 + window : new_ub2) = arr(:, lb2:ub2)

    call move_alloc(newarr, arr)
end subroutine pad_2d_real

subroutine pad_2d_int(arr, window)
    integer, allocatable, intent(inout) :: arr(:,:)
    integer, intent(in) :: window
    integer, allocatable :: newarr(:,:)
    integer :: lb1, ub1, lb2, ub2, data_len, new_ub2, k, src_day, dest_day

    ! --- basic checks ---
    if (.not. allocated(arr)) then
        call loge('pad_2d_int: array not allocated!')
        return
    end if
    if (window <= 0) then
        call logw('pad_2d_int: non-positive warmup window!')
        return
    end if

    ! --- bounds and sizes ---
    lb1 = lbound(arr, 1); ub1 = ubound(arr, 1)
    lb2 = lbound(arr, 2); ub2 = ubound(arr, 2)

    data_len = ub2 - lb2 + 1
    if (data_len <= 0) then
        call logw('pad_2d_int: no data days to pad. The array is empty?')
        return
    end if

    if (window > data_len .and. mod(window, data_len) /= 0) then
        call logw('pad_2d_int: warmup window (' // itoa(window) // ') is not a multiple of ' &
                 // itoa(data_len)    // ' days; last repetition will be partial.')
    end if

    ! --- allocate output: warmup + original data ---
    new_ub2 = lb2 + window + data_len - 1
    allocate(newarr(lb1:ub1, lb2:new_ub2))

    ! --- 1) warmup section: cycle through original days ---
    do k = 0, window - 1
        src_day  = lb2 + mod(k, data_len)   ! cycles over lb2..ub2
        dest_day = lb2 + k                  ! warmup = first window days
        newarr(:, dest_day) = arr(:, src_day)
    end do

    ! --- 2) append original data once ---
    newarr(:, lb2 + window : new_ub2) = arr(:, lb2:ub2)

    call move_alloc(newarr, arr)
end subroutine pad_2d_int

subroutine pad_2d_bool(arr, window)
    logical, allocatable, intent(inout) :: arr(:,:)
    integer, intent(in) :: window
    logical, allocatable :: newarr(:,:)
    integer :: lb1, ub1, lb2, ub2, data_len, new_ub2, k, src_day, dest_day

    ! --- basic checks ---
    if (.not. allocated(arr)) then
        call loge('pad_2d_bool: array not allocated!')
        return
    end if
    if (window <= 0) then
        call logw('pad_2d_bool: non-positive warmup window!')
        return
    end if

    ! --- bounds and sizes ---
    lb1 = lbound(arr, 1); ub1 = ubound(arr, 1)
    lb2 = lbound(arr, 2); ub2 = ubound(arr, 2)

    data_len = ub2 - lb2 + 1
    if (data_len <= 0) then
        call logw('pad_2d_bool: no data days to pad. The array is empty?')
        return
    end if

    if (window > data_len .and. mod(window, data_len) /= 0) then
        call logw('pad_2d_bool: warmup window (' // itoa(window) // ') is not a multiple of ' &
                 // itoa(data_len)    // ' days; last repetition will be partial.')
    end if

    ! --- allocate output: warmup + original data ---
    new_ub2 = lb2 + window + data_len - 1
    allocate(newarr(lb1:ub1, lb2:new_ub2))

    ! --- 1) warmup section: cycle through original days ---
    do k = 0, window - 1
        src_day  = lb2 + mod(k, data_len)   ! cycles over lb2..ub2
        dest_day = lb2 + k                  ! warmup = first window days
        newarr(:, dest_day) = arr(:, src_day)
    end do

    ! --- 2) append original data once ---
    newarr(:, lb2 + window : new_ub2) = arr(:, lb2:ub2)

    call move_alloc(newarr, arr)
end subroutine pad_2d_bool

subroutine pause_and_stop()
    print *, ''
    print *, 'Terminating program.'
    call wait_for_input()
    stop
end subroutine pause_and_stop

subroutine open_input_file(path, reckless, unit)
    character(len=*), intent(in) :: path
    logical, intent(in) :: reckless      ! if .true., skips checks on file structure. .false. by default; modified in command line
    integer, intent(out) :: unit
    integer :: ios
    logical :: exists
    character(len=:), allocatable :: line1, line2, line3
    character(len=10), dimension(3) :: line_type

    inquire(file=path, exist=exists)
    if (.not. exists) then
        call loge('Input file not found at '//trim(path)//'. Is this path correct? Check your main settings file')
        call pause_and_stop()
    end if

    open(newunit=unit, file=path, status='old', action='read', iostat=ios)
    if (ios /= 0) then
        call loge("Input  file: "//trim(path)//" exists but can't be opened.")
        call pause_and_stop()
    end if

    ! Skips the first two lines (comment and header)
    call read_full_line(unit, line1, ios)
    if (ios == 0) call read_full_line(unit, line2, ios)
    if (ios /= 0) then
        call loge("Can't read the first two lines in input file: "//trim(path))
        call pause_and_stop()
    end if

    if (reckless) return ! Leaves the subroutine without checking the file's structure

!   vvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvv optional checks vvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvv

    rewind(unit=unit)
    ! Assumes a standard structure of the first three lines: comment --> header --> data
    call read_full_line(unit, line1, ios)
    if (ios == 0) call read_full_line(unit, line2, ios)
    if (ios == 0) call read_full_line(unit, line3, ios)
    if (ios /= 0) then
        call loge("Can't read the first three lines in input file: "//trim(path))
        call pause_and_stop()
    end if

    call clean_whitespace(line1)
    call clean_whitespace(line2)
    call clean_whitespace(line3)
    call classify_input_line(line1, line_type(1))
    call classify_input_line(line2, line_type(2))
    call classify_input_line(line3, line_type(3))

    if (line_type(1) == 'data') then
        call loge('First line in input file '//trim(path)//' appears to contain numerical data: '//trim(line1)//'. &
                 &Please ensure the first line contains a comment (can be left blank). In case this is in fact a comment &
                 &(i.e. not data), you can either: 1. Modify it, making it look more like a text string; 2. Use the -reckless &
                 &(-r) argument to ignore input files checks (not recommended).')
        call pause_and_stop()
    end if
    if (line_type(2) == 'data') then
        call loge('Second line in input file '//trim(path)//' appears to contain numerical data: '//trim(line2)//'. &
                 &Please ensure the second line contains the header (fist line should be a comment). &
                 &Is this a mistake? Please let the developers know, and use the -r command line argument as a temporary fix.')
        call pause_and_stop()
    end if
    if (line_type(2) == 'empty') then
        call loge('Second line in input file '//trim(path)//' appears to be empty: '//trim(line2)//'. &
                 & Please ensure the second line contains the header (fist line should be a comment). &
                 &Is this a mistake? Please let the developers know, and use the -r command line argument as a temporary fix.')
        call pause_and_stop()
    end if
    if (line_type(3) /= 'data') then
        call loge('Third line in input file '//trim(path)//" doesn't seem to contain numerical data: "//trim(line3)//'. &
                 &This line should be the first line of data (first is comment; second is header). &
                 &Is this a mistake? Please let the developers know, and use the -r command line argument as a temporary fix.')
        call pause_and_stop()
    end if

!    print *, "successfully opened file ", trim(path), ", whose format seems correct."
    ! Prepare file for reading data (cursor at line 3)
    rewind(unit)
    call read_full_line(unit, line1, ios)
    if (ios == 0) call read_full_line(unit, line2, ios)

end subroutine open_input_file

! classify a line into "string", "data", or "empty"
! Used when opening input files to check the correctness of their structure.
subroutine classify_input_line(line, line_type)
    character(len=*), intent(in) :: line
    character(len=10), intent(out) :: line_type
    character(len=100) :: line_temp
    character(len=100), allocatable :: tokens(:)
    integer :: i, ios, nfields, numeric_tokens
    real(rk) :: a_real_number

    numeric_tokens = 0
    line_temp = line

    call replace_char(line_temp,',',' ')
    call replace_char(line_temp,';',' ')

    if (line_temp == '') then
        line_type = 'empty'
        return
    end if

    allocate(tokens(100)) ! arbitrary "big enough" size
    tokens = ''           ! Initialize tokens to empty strings
    call split_into_tokens(line_temp, tokens, nfields)

    ! Tries to read each token as a real number to decide if it's numeric or not
    do i = 1, nfields
        read(tokens(i), *, iostat=ios) a_real_number
        if (ios == 0) numeric_tokens = numeric_tokens + 1
        if (tokens(i) == '*') numeric_tokens = numeric_tokens + 1 ! "*" is considered numeric (signals a missing value e.g. for percolation parameters)
    end do

    ! Classifies the line depending on the number of numeric tokens
    if (nfields == 0) then
        line_type = 'empty'
    else if (numeric_tokens >= merge(nfields-1, 0, nfields>1)) then ! -1: small buffer, some input files (e.g. landuse_db.txt as of july 2025) contains a string along numerical data
        line_type = 'data'
    else
        line_type = 'string'
    end if
end subroutine classify_input_line

subroutine get_sim_duration(tot_cells, sim_days, clock_start, time_string, time_milliseconds_standard)
    integer(kind=8), intent(in) :: clock_start
    integer, intent(in) :: tot_cells, sim_days
    character(len=8), intent(out) :: time_string ! time in hh:mm:ss format
    real(rk), intent(out) :: time_milliseconds_standard

    integer(kind=8) :: clock_end, clock_rate ! 64-bit integer is the best practice for system_clock arguments
    real(rk) :: time
    integer :: hours, minutes, seconds
    character(len=2) :: hh, mm, ss

    ! Obtains the total simulation time in seconds
    call system_clock(clock_end, count_rate=clock_rate)
    time = real(clock_end - clock_start, kind = rk)/real(clock_rate, kind = rk)

    time_milliseconds_standard = (time/(tot_cells*(real(sim_days, kind=rk)/365.25_rk)))*1000

    hours = int(time / 3600._rk)
    time = time - hours * 3600._rk
    minutes = int(mod(time, 3600._rk) / 60._rk)
    time = time - minutes * 60._rk
    seconds = int(time)

    write(hh, '(I2.2)') hours
    write(mm, '(I2.2)') minutes
    write(ss, '(I2.2)') seconds

    time_string = hh // ":" // mm // ":" // ss
end subroutine

function solve_simple_math(a, op, b) result(res)
    real(rk), intent(in) :: a, b
    character(len=*), intent(in) :: op
    real(rk) :: res

    select case (trim(op))
        case('+')
            res = a + b
        case('-')
            res = a - b
        case('*')
            res = a * b
        case('/')
            if (b == 0._rk) then
                call loge("Division by zero in solve_simple_math.")
                res = 0._rk
            else
                res = a / b
            end if
        case('^')
            res = a ** b
        case default
            call loge("Unknown operator '"//trim(op)//"' in solve_simple_math.")
            res = 0._rk
    end select
end function solve_simple_math

subroutine append_real(arr, val)
    real(rk), allocatable, intent(inout) :: arr(:)
    real(rk),               intent(in)    :: val
    integer :: n

    if (.not. allocated(arr)) then
        allocate(arr(1)); arr(1) = val
    else
        n = size(arr)
        call resize_1d_array(arr, n+1)
        arr(n+1) = val
    end if
end subroutine

! Inserts val into arr at position pos, shifting elements at pos and beyond to the right.
subroutine splice_real(arr, pos, val)
    real(rk), allocatable, intent(inout) :: arr(:)
    real(rk), intent(in) :: val
    integer, intent(in) :: pos
    integer :: n

    n = size(arr)
    call resize_1d_array(arr, n+1) ! grows to n+1, preserves existing 1..n
    if (pos <= n) then
        arr(pos+1:n+1) = arr(pos:n) ! shift right
    end if
    arr(pos) = val
end subroutine

! Useful when reading a table from a text file, where columns can be separated by spaces or tabs.
subroutine split_txt_columns(line, columns)
    character(len=*), intent(in)                 :: line
    character(len=128), allocatable, intent(out) :: columns(:)

    character(len=:), allocatable :: s
    integer :: L, i, j, k, n

    s = line
    call normalize_for_split(s)      ! keep TABs; map CR/LF & weird bytes to space
    L = len_trim(s)
    allocate(columns(0))
    n = 0
    i = 1

    do while (i <= L)
        ! Skip delimiters at the front: any TABs, or runs of >=2 spaces
        if (s(i:i) == char(9)) then
            do while (i <= L .and. s(i:i) == char(9)); i = i + 1; end do
            cycle
        else if (s(i:i) == ' ') then
            j = i
            do while (j <= L .and. s(j:j) == ' '); j = j + 1; end do
            if (j - i >= 2) then
                i = j
                cycle
            end if
            ! single space is not a delimiter → falls through to token parsing
        end if

        ! Start of token at i
        j = i
        do
            if (j > L) exit
            if (s(j:j) == char(9)) exit                ! TAB ends token
            if (s(j:j) == ' ') then
                k = j
                do while (k <= L .and. s(k:k) == ' '); k = k + 1; end do
                if (k - j >= 2) exit                    ! 2+ spaces end token
                j = k                                   ! single space belongs to token
                cycle
            end if
            j = j + 1
        end do

        call append_token(columns, s(i:merge(j-1, i, j>i)))  ! safe even if j==i
        i = j
    end do
end subroutine split_txt_columns

pure subroutine normalize_for_split(str)
    character(len=*), intent(inout) :: str
    integer :: p, c
    do p = 1, len(str)
        c = iachar(str(p:p))
        ! keep TAB (9); map CR/LF and other control/non-ASCII to space
        if (c==10 .or. c==13 .or. c<32 .or. c==127 .or. c>126) then
        if (c /= 9) str(p:p) = ' '
        end if
    end do
end subroutine normalize_for_split

subroutine append_token(arr, token)
    character(len=128), allocatable, intent(inout) :: arr(:)
    character(len=*),              intent(in)      :: token
    character(len=128), allocatable :: tmp(:)
    integer :: m
    m = size(arr)
    allocate(tmp(m+1))
    if (m > 0) tmp(1:m) = arr
    call move_alloc(tmp, arr)
    arr(m+1) = adjustl(token)  ! pads/truncates to len=128
end subroutine append_token

subroutine move_back_one_line(unit)
    integer, intent(in) :: unit
    integer :: pos, new_pos, ios
    character(len=1) :: ch

    ! Get current position in the file
    inquire(unit=unit, pos=pos)
    new_pos = pos - 2
    if (new_pos < 1) new_pos = 1

    ! Scan backwards for the previous newline
    do while (new_pos > 1)
        inquire(unit=unit, pos=new_pos)
        read(unit, pos=new_pos, iostat=ios) ch
        if (ios /= 0) exit
        if (ch == new_line('a')) exit
        new_pos = new_pos - 1
    end do

    ! Set file position to the start of the previous line
    inquire(unit=unit, pos=new_pos)
end subroutine move_back_one_line

! Parses a string that looks like ">= 3.5" into a sign (">=") and a value ("3.5") (value is still a string - might include keywords)
subroutine parse_sign_and_value(string, sign, val)
    character(len=*), intent(in) :: string
    character(len=2), intent(out) :: sign
    character(len=*), intent(out) :: val

    character(len=len(string)) :: str

    str = adjustl(trim(string))
    sign = ''
    val = ''

    ! Check for two-character signs
    if (len_trim(str) >= 2) then
        select case (str(1:2))
            case('<=', '>=', '==', '/=', '!=', '<<', '>>')
                sign = str(1:2)
                val = adjustl(str(3:))
                return
        end select
    end if

    ! Check for one-character signs
    if (len_trim(str) >= 1) then
        select case (str(1:1))
            case('<', '>', '=')
                sign = str(1:1)
                val = adjustl(str(2:))
                return
        end select
    end if

    ! If no sign found, treat as equality
    sign = '='
    val = str
end subroutine parse_sign_and_value

function trim_array(array) result(trimmed_array)
    character(len=*), intent(in) :: array(:)
    character(len=len(array(1))), allocatable :: trimmed_array(:)
    integer :: i, count

    count = 0
    do i = 1, size(array)
        if (trim(array(i)) /= '') count = count + 1
    end do
    allocate(character(len=len(array(1))) :: trimmed_array(count))
    count = 0
    do i = 1, size(array)
        if (trim(array(i)) /= '') then
            count = count + 1
            trimmed_array(count) = trim(array(i))
        end if
    end do
end function trim_array

    ! Append string S to character array ARR, preserving ARR's element length.
    ! Works whether ARR is allocated or not. Element length stays LEN(ARR).
subroutine append_str(arr, s)
  character(len=*), allocatable, intent(inout) :: arr(:)  ! assumed-length
  character(len=*),               intent(in)    :: s

  integer :: n, L

  L = len(arr)                    ! element length (fixed by the caller)
  if (allocated(arr)) then
     n = size(arr)
  else
     n = 0
  end if

  block
    character(len=L), allocatable :: tmp(:)
    allocate(tmp(n+1))
    if (n > 0) tmp(1:n) = arr
    tmp(n+1) = s         ! pads or truncates to L automatically
    call move_alloc(tmp, arr)
  end block
end subroutine append_str

subroutine parse_by_quotes(line, fields)
  ! Parse a line into quoted fields.
  ! - Fields may be adjacent (no delimiter needed).
  ! - Supports '...' and "..." with doubled-quote escapes:  'it''s', "a ""quote"""
  ! - Unquoted chunks (if present) split on space or tab.
  character(len=*), intent(in)                  :: line
  character(len=512), allocatable, intent(out) :: fields(:)

  integer :: i, L, start, n, new_n
  character(len=1) :: q
  character(len=512) :: tok   ! scratch token buffer

  L = len_trim(line)
  allocate(fields(0))
  i = 1

  do while (i <= L)
    ! Skip inter-field spaces/tabs
    do while (i <= L .and. (line(i:i) == ' ' .or. line(i:i) == char(9)))
      i = i + 1
    end do
    if (i > L) exit

    if (line(i:i) == "'" .or. line(i:i) == '"') then
      ! -------- quoted field --------
      q = line(i:i); i = i + 1
      tok = ''; n = 0
      do while (i <= L)
        if (line(i:i) == q) then
          if (i+1 <= L .and. line(i+1:i+1) == q) then
            ! doubled quote -> literal quote character
            if (n < len(tok)) then
              n = n + 1; tok(n:n) = q
            end if
            i = i + 2
          else
            i = i + 1
            exit
          end if
        else
          if (n < len(tok)) then
            n = n + 1; tok(n:n) = line(i:i)
          end if
          i = i + 1
        end if
      end do

      new_n = size(fields) + 1
      call resize_1d_array(fields, new_n)
      fields(new_n) = tok(1:n)   ! padded/truncated to len(fields) automatically

    else
      ! -------- unquoted field (fallback) --------
      start = i
      do while (i <= L .and. line(i:i) /= ' ' .and. line(i:i) /= char(9))
        i = i + 1
      end do

      new_n = size(fields) + 1
      call resize_1d_array(fields, new_n)
      if (i-1 >= start) then
        fields(new_n) = line(start:i-1)
      else
        fields(new_n) = ''        ! empty (shouldn’t happen, but safe)
      end if
    end if
  end do
end subroutine parse_by_quotes

! todo: this isn't really needed, try to find a work around instead of calling it
subroutine build_string_array(arr,s1,s2,s3,s4,s5,s6,s7,s8,s9,s10,s11,s12,s13,s14,s15,s16,s17,s18,s19,s20,s21,s22,s23)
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
end subroutine build_string_array

! todo: extend usage whenever there are optional flags
pure function check_optional_flag(flag) result(val)
    logical, intent(in), optional :: flag
    logical :: val
    if (present(flag)) then
        val = flag
    else
        val = .false.
    end if
end function check_optional_flag

pure function array_to_string_int(a, sep, prefix, suffix) result(s)
    integer, intent(in) :: a(:)
    character(len=*), optional, intent(in) :: sep, prefix, suffix
    character(len=:), allocatable :: s
    character(len=:), allocatable :: sp, pre, suf
    integer :: i
    sp  = merge(sep, ',', present(sep))
    pre = merge(prefix, '', present(prefix))
    suf = merge(suffix, '', present(suffix))
    s = pre
    do i = 1, size(a)
        if (i > 1) s = s // sp // ' '
        s = s // itoa(a(i))
    end do
    s = s // suf
end function array_to_string_int

pure function array_to_string_real(a, sep, prefix, suffix) result(s)
    real(rk), intent(in) :: a(:)
    character(len=*), optional, intent(in) :: sep, prefix, suffix
    character(len=:), allocatable :: s
    character(len=:), allocatable :: sp, pre, suf
    integer :: i
    sp  = merge(sep, ',', present(sep))
    pre = merge(prefix, '', present(prefix))
    suf = merge(suffix, '', present(suffix))
    s = pre
    do i = 1, size(a)
        if (i > 1) s = s // sp // ' '
        s = s // ftoa(a(i))
    end do
    s = s // suf
end function array_to_string_real

pure function array_to_string_string(a, sep, prefix, suffix) result(s)
    character(len=*), intent(in) :: a(:)
    character(len=*), optional, intent(in) :: sep, prefix, suffix
    character(len=:), allocatable :: s
    character(len=:), allocatable :: sp, pre, suf
    integer :: i
    sp  = merge(sep, ',', present(sep))
    pre = merge(prefix, '', present(prefix))
    suf = merge(suffix, '', present(suffix))
    s = pre
    do i = 1, size(a)
        if (i > 1) s = s // sp // ' '
        s = s // a(i)(1:len_trim(a(i)))
    end do
    s = s // suf
end function array_to_string_string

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
    newval(n+1) = compact_real_string(x)
end function

pure function compact_real_string(value) result(string)
    real(rk), intent(in) :: value
    character(len=:), allocatable :: string
    character(len=32) :: dummy
    real(rk) :: abs_value

    abs_value = abs(value)

    if (abs_value /= 0._rk .and. abs_value < 1.e-99_rk) then
        string = '0.0000'
        return
    end if

    if (abs_value /= 0._rk .and. (abs_value < 1.e-3_rk .or. abs_value >= 1.e4_rk)) then
        write(dummy, '(ES10.3E2)') value
    else
        write(dummy, '(F0.4)') value
    end if

    string = trim(adjustl(dummy))

    if (len(string) >= 2) then
        if (string(1:2) == '-.') then
            string = '-0' // string(2:)
        else if (string(1:1) == '.') then
            string = '0' // string
        end if
    else if (len(string) == 1) then
        if (string(1:1) == '.') string = '0.'
    end if
end function compact_real_string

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

function add_bool_to_array(val, x) result(newval)
    character(len=*), allocatable, intent(in) :: val(:)
    logical, intent(in) :: x
    character(len=len(val)), allocatable :: newval(:)
    integer :: n
    n = size(val)
    allocate(newval(n+1))
    if (n > 0) newval(1:n) = val
    if (x) then
        newval(n+1) = 'TRUE'
    else
        newval(n+1) = 'FALSE'
    end if
end function add_bool_to_array

pure function percent_string(part, total) result(percent)
    real(rk), intent(in) :: part, total
    character(len=16) :: percent
    real(rk) :: pct

    if (total > 0._rk) then
        pct = 100._rk * part / total
    else
        pct = 0._rk
    end if

    write(percent, '(F6.2," %")') pct
    percent = adjustl(percent)
end function percent_string

function path_to_sibiling_file(base_path, filename) result(path)
    character(len=*), intent(in) :: base_path, filename
    character(len=512) :: path
    integer :: split

    split = scan(trim(base_path), trim(delimiter), back=.true.)
    if (split > 0) then
        path = trim(base_path(:split))//trim(filename)
    else
        path = trim(filename)
    end if
end function path_to_sibiling_file

end module mod_utility
