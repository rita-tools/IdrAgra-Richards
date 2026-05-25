module mod_logger
use, intrinsic :: iso_c_binding
implicit none
private
public :: log_error, log_warn, log_info, log_level, loge, logw, logi

integer, parameter :: log_error=0, log_warn=1, log_info=2
integer :: log_level = log_info  ! set this once from CLI if you want

contains

! loge, logv, logi accpet the same arguments and behave the same way, they only pass a different prefix to print_log() todo: would calling print_log directly improve the performance?
subroutine loge(msg, date, cell, lyr_n, hour)
    character(len=*),           intent(in) :: msg
    character(len=*), optional, intent(in) :: date
    integer,          optional, intent(in) :: cell, lyr_n, hour
    call print_log(log_error, 'E', msg, date, cell, lyr_n, hour)
end subroutine

subroutine logw(msg, date, cell, lyr_n, hour)
    character(len=*),           intent(in) :: msg
    character(len=*), optional, intent(in) :: date
    integer,          optional, intent(in) :: cell, lyr_n, hour
    call print_log(log_warn, 'W', msg, date, cell, lyr_n, hour)
end subroutine

subroutine logi(msg, date, cell, lyr_n, hour)
    character(len=*),           intent(in) :: msg
    character(len=*), optional, intent(in) :: date
    integer,          optional, intent(in) :: cell, lyr_n, hour
    call print_log(log_info, 'I', msg, date, cell, lyr_n, hour)
end subroutine

! Core log-printing subroutine
subroutine print_log(level, prefix, msg, date, cell, lyr_n, hour)
    integer,          intent(in) :: level
    character(len=1), intent(in) :: prefix
    character(len=*), intent(in) :: msg
    character(len=*), optional, intent(in) :: date
    integer,          optional, intent(in) :: cell, lyr_n, hour

    character(len=:), allocatable :: header

    if (level > log_level) return

    header = build_log_header(prefix, date, cell, lyr_n, hour)

    !$omp critical(idragra_log)
    write(*,'(a,1x,a)') header, trim(msg) ! slightly better performance compared to "print *, header//' '//,msg" (due to not having concatenations)
    !$omp end critical(idragra_log)
end subroutine print_log

function build_log_header(prefix, date, cell, lyr_n, hour) result(hdr)
    character(len=1), intent(in) :: prefix ! 'E', 'W', or 'I', case-insensitive
    character(len=10), optional, intent(in) :: date
    integer, optional, intent(in) :: cell, lyr_n, hour

    character(len=:), allocatable :: hdr, pfx
    character(len=32) :: hour_str
    character(len=16) :: cell_str, lyr_str
    character(len=128) :: tmp

    ! --- Prefix ---
    select case (prefix)
    case ('E','e'); pfx = colorize_pfx('[E]', 'E')
    case ('W','w'); pfx = colorize_pfx('[W]', 'W')
    case default; pfx = colorize_pfx('[I]', 'I')
    end select

    ! --- Date/Hour ---
    if (present(date)) then
        if (present(hour)) then
            write(hour_str, '(I2.2,":00")') hour
            tmp = pfx//' '//trim(date)//', '//trim(hour_str)
        else
            tmp = pfx//' '//trim(date)
        end if
    else
        tmp = pfx//' '
    end if

    ! --- Cell ---
    if (present(cell)) then
        write(cell_str, '(I0)') cell
        tmp = trim(tmp)//' - Cell '//trim(cell_str)
    end if

    ! --- Layer ---
    if (present(lyr_n)) then
        write(lyr_str, '(I0)') lyr_n
        tmp = trim(tmp)//', layer '//trim(lyr_str)
    end if

    hdr = trim(tmp)//':'
end function build_log_header

! Wraps tag (e.g., "[E]") with an ANSI color based on kind: E/W/I
pure function colorize_pfx(tag, kind) result(colored)
    character(len=*), intent(in) :: tag, kind
    character(len=:), allocatable :: colored
    character(len=2), parameter :: ESC   = achar(27)//'['         ! "\x1b["
    character(len=4), parameter :: RESET = ESC//'0m'              ! "\x1b[0m"
    character(len=5), parameter :: RED   = ESC//'31m'             ! "\x1b[31m"
    character(len=5), parameter :: YEL   = ESC//'33m'             ! "\x1b[33m"
    character(len=5), parameter :: GRN   = ESC//'32m'             ! "\x1b[32m"

    select case (kind(1:1))
    case ('E','e'); colored = RED//tag//RESET
    case ('W','w'); colored = YEL//tag//RESET
    case default; colored = GRN//tag//RESET
    !case default; colored = tag ! Switch for non-colored infos [I]
    end select
end function colorize_pfx


! ----------------------- Interop with C ABI for logging from other languages -----------------------
! These are more verbose and expensive due to bind(C) not allowing assumed-length strings and optional arguments.

subroutine log_emit_c(level, msg, msg_len, date, date_len, cell, lyr_n, hour)  &
    bind(C, name="log_emit_c")
    ! ----- Interop dummies (C ABI) -----
    integer(c_int), value :: level
    integer(c_int), value :: msg_len
    character(kind=c_char), intent(in) :: msg(*)     ! use msg_len to slice
    integer(c_int), value :: date_len
    character(kind=c_char), intent(in) :: date(*)    ! use date_len to slice
    integer(c_int), value :: cell, lyr_n, hour       ! use sentinels for "missing"

    ! ----- Fortran locals -----
    character(len=:), allocatable :: fmsg, fdate
    logical :: has_date, has_cell, has_lyr, has_hour

    ! Convert C char arrays (not NUL-terminated necessarily) using provided lengths
    if (msg_len < 0) then
        call loge("log_emit_c: invalid msg_len")
        return
    end if

    allocate(character(len=msg_len) :: fmsg)
    if (msg_len > 0) fmsg = transfer(msg(1:msg_len), fmsg)  ! fast copy

    has_date = (date_len > 0)
    if (has_date) then
    allocate(character(len=date_len) :: fdate)
    fdate = transfer(date(1:date_len), fdate)
    end if

    ! Treat these integers as not provided if they are an extreme, sentinel value set on the caller side
    has_cell = (cell  > -huge(0_c_int)) ! Safer than the original: has_cell = (cell  /= int(-huge(0_c_int), kind=c_int))
    has_lyr  = (lyr_n > -huge(0_c_int))
    has_hour = (hour  > -huge(0_c_int))

    ! Call your existing logging API
    select case (level)
    case (0)   ! error
    if (has_date .and. has_cell .and. has_lyr .and. has_hour) then
        call loge(fmsg, fdate, cell, lyr_n, hour)
    elseif (has_date .and. has_cell .and. has_lyr) then
        call loge(fmsg, fdate, cell, lyr_n)
    elseif (has_date .and. has_cell) then
        call loge(fmsg, fdate, cell)
    elseif (has_date) then
        call loge(fmsg, fdate)
    elseif (has_cell .and. has_lyr .and. has_hour) then
        call loge(fmsg, cell=cell, lyr_n=lyr_n, hour=hour)
    elseif (has_cell .and. has_lyr) then
        call loge(fmsg, cell=cell, lyr_n=lyr_n)
    elseif (has_cell .and. has_hour) then
        call loge(fmsg, cell=cell, hour=hour)
    elseif (has_cell) then
        call loge(fmsg, cell=cell)
    else
        call loge(fmsg)
    end if
    case (1)   ! warn
    if (has_date .and. has_cell .and. has_lyr .and. has_hour) then
        call logw(fmsg, fdate, cell, lyr_n, hour)
    elseif (has_date .and. has_cell .and. has_lyr) then
        call logw(fmsg, fdate, cell, lyr_n)
    elseif (has_date .and. has_cell) then
        call logw(fmsg, fdate, cell)
    elseif (has_date) then
        call logw(fmsg, fdate)
    elseif (has_cell .and. has_lyr .and. has_hour) then
        call logw(fmsg, cell=cell, lyr_n=lyr_n, hour=hour)
    elseif (has_cell .and. has_lyr) then
        call logw(fmsg, cell=cell, lyr_n=lyr_n)
    elseif (has_cell .and. has_hour) then
        call logw(fmsg, cell=cell, hour=hour)
    elseif (has_cell) then
        call logw(fmsg, cell=cell)
    else
        call logw(fmsg)
    end if
    case default   ! info and anything else
    if (has_date .and. has_cell .and. has_lyr .and. has_hour) then
        call logi(fmsg, fdate, cell, lyr_n, hour)
    elseif (has_date .and. has_cell .and. has_lyr) then
        call logi(fmsg, fdate, cell, lyr_n)
    elseif (has_date .and. has_cell) then
        call logi(fmsg, fdate, cell)
    elseif (has_date) then
        call logi(fmsg, fdate)
    elseif (has_cell .and. has_lyr .and. has_hour) then
        call logi(fmsg, cell=cell, lyr_n=lyr_n, hour=hour)
    elseif (has_cell .and. has_lyr) then
        call logi(fmsg, cell=cell, lyr_n=lyr_n)
    elseif (has_cell .and. has_hour) then
        call logi(fmsg, cell=cell, hour=hour)
    elseif (has_cell) then
        call logi(fmsg, cell=cell)
    else
        call logi(fmsg)
    end if
    end select
end subroutine log_emit_c

end module mod_logger
