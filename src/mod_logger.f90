module mod_logger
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

! Core implementation for the scalar-message version
subroutine print_log(level, prefix, msg, date, cell, lyr_n, hour)
    integer,          intent(in) :: level
    character(len=1), intent(in) :: prefix
    character(len=*), intent(in) :: msg
    character(len=*), optional, intent(in) :: date
    integer,          optional, intent(in) :: cell, lyr_n, hour

    character(len=:), allocatable :: header

    if (level > log_level) return

    header = build_log_header(prefix, date, cell, lyr_n, hour)

    write(*,'(a,1x,a)') header, trim(msg) ! slightly better performance compared to "print *, header//' '//,msg" (due to not having concatenations)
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

end module mod_logger