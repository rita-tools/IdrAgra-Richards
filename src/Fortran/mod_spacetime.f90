! This module contains procedures that deal with daytime calculations, leap years, ...
! i.e. things that are either space- (geographic location) or time- related
! todo: consider splitting into mod_datetime and mod_geography
module mod_spacetime
use mod_utility, only: rk, pi, pause_and_stop
use mod_logger, only: loge, logw, logi
implicit none
private
public :: get_sim_length, is_leap, get_date_string, build_date_strings, update_doy, to_hourly_et0, to_hourly_rain, date_type, &
        & fill_date, add_days, get_daylight_hrs, parse_date, parse_season_date, same_month_day_in_year, doy_in_year,          &
        & date_to_ordinal, is_date_string_yearless

type date_type
    integer::day
    integer::month
    integer::year
    integer::doy
    integer::weekday
end type date_type

! todo: consider adding "days_in_month" as a module-level variable
contains

! Converts an input string (yyyy-mm-dd) to a type(date_type) variable
function parse_date(str) result(dt)
    character(len=*), intent(in) :: str
    type(date_type) :: dt
    integer :: dd, mm, yyyy, ios

    read(str, '(I4,1X,I2,1X,I2)', iostat=ios) yyyy, mm, dd

    if (ios /= 0 .or. .not. is_a_valid_date(dd, mm, yyyy)) then
        call loge('Could not correctly parse string "'//trim(str)//'" as a date. Is it in the correct format (yyyy-mm-dd)?')
        call pause_and_stop
    end if

    dt%day = dd
    dt%month = mm
    dt%year = yyyy
    call fill_date(dt)
end function parse_date

! Converts an irrigation-season date string to a date.
! Accepted formats are yyyy-mm-dd, ****-mm-dd, and mm-dd.
! Wildcard-year inputs use reference_year only to calculate doy/weekday; the month/day is what matters.
function parse_season_date(str, reference_year) result(dt)
    character(len=*), intent(in) :: str
    integer, intent(in) :: reference_year
    type(date_type) :: dt

    character(len=10) :: clean_str
    integer :: dd, mm, ios

    clean_str = adjustl(str)

    if (len_trim(clean_str) == 5) then
        read(clean_str, '(I2,1X,I2)', iostat=ios) mm, dd
    else if (len_trim(clean_str) == 10 .and. clean_str(1:4) == '****') then
        read(clean_str(6:10), '(I2,1X,I2)', iostat=ios) mm, dd
    else
        dt = parse_date(clean_str)
        return
    end if

    if (ios /= 0 .or. .not. is_a_valid_date(dd, mm, reference_year)) then
        call loge('Could not correctly parse irrigation-season date "'//trim(str)//&
                & '". Accepted formats are yyyy-mm-dd, ****-mm-dd, and mm-dd.')
        call pause_and_stop
    end if

    dt%day = dd
    dt%month = mm
    dt%year = reference_year
    call fill_date(dt)
end function parse_season_date

function same_month_day_in_year(dt, year) result(new_date)
    type(date_type), intent(in) :: dt
    integer, intent(in) :: year
    type(date_type) :: new_date

    character(len=5) :: month_day
    character(len=10) :: year_str

    if (.not. is_a_valid_date(dt%day, dt%month, year)) then
        write(month_day, '(I2.2, "-", I2.2)') dt%month, dt%day
        write(year_str, '(I0)') year
        call loge('Cannot use recurring date '//month_day//' in year '//trim(year_str)//&
                & ' because that month/day does not exist.')
        call pause_and_stop
    end if

    new_date = dt
    new_date%year = year
    call fill_date(new_date)
end function same_month_day_in_year

function doy_in_year(dt, year) result(doy)
    type(date_type), intent(in) :: dt
    integer, intent(in) :: year
    integer :: doy
    type(date_type) :: new_date

    new_date = same_month_day_in_year(dt, year)
    doy = new_date%doy
end function doy_in_year

function date_to_ordinal(dt) result(ordinal)
    type(date_type), intent(in) :: dt
    integer :: ordinal, year

    ordinal = dt%doy
    do year = 1, dt%year - 1
        ordinal = ordinal + merge(366, 365, is_leap(year))
    end do
end function date_to_ordinal

pure function is_a_valid_date(dd, mm, yyyy) result(is_valid)
    integer, intent(in) :: dd, mm, yyyy
    logical :: is_valid
    integer :: days_in_month(12)

    days_in_month = [31,28,31,30,31,30,31,31,30,31,30,31]

    is_valid = yyyy >= 1 .and. mm >= 1 .and. mm <= 12
    if (.not. is_valid) return

    if (is_leap(yyyy)) days_in_month(2) = 29
    is_valid = dd >= 1 .and. dd <= days_in_month(mm)
end function is_a_valid_date

function is_date_string_yearless(str) result(is_yearless)
    character(len=*), intent(in) :: str
    logical :: is_yearless
    character(len=10) :: clean_str

    clean_str = adjustl(str)
    is_yearless = len_trim(clean_str) == 5 .or. (len_trim(clean_str) == 10 .and. clean_str(1:4) == '****')
end function is_date_string_yearless

! calculates doy and weekday from day, month and year
pure subroutine fill_date(dt)
    type(date_type), intent(inout) :: dt
    integer, dimension(12) :: days_in_month
    integer :: y, m, d, i

    ! Calculate DOY
    days_in_month = [31,28,31,30,31,30,31,31,30,31,30,31]
    if (is_leap(dt%year)) days_in_month(2) = 29
    dt%doy = dt%day
    if (dt%month > 1) dt%doy = dt%doy + sum(days_in_month(1:dt%month-1))

    ! Calculate weekday using Zeller's Congruence (1=Monday, ..., 7=Sunday)
    y = dt%year
    m = dt%month
    d = dt%day
    if (m < 3) then
        m = m + 12
        y = y - 1
    end if
    i = mod(d + int((13*(m+1))/5) + y + int(y/4) - int(y/100) + int(y/400), 7)
    dt%weekday = mod(i + 5, 7) + 1  ! 1=Monday, ..., 7=Sunday
end subroutine fill_date

! for each year of simulation, sums 365 (366 if leap year) to sim_length.
! treats all years as full-years (365/366 days), and corrects for mid-year start/end dates at the end.
pure function get_sim_length(start_date, end_date) result(sim_length)
    type(date_type), intent(in) :: start_date, end_date
    integer :: sim_length, start_buffer, end_buffer, year

    sim_length = 0
    do year = start_date%year, end_date%year
        sim_length = sim_length + merge(366, 365, is_leap(year))
    end do

    start_buffer = start_date%doy - 1
    end_buffer = merge(366, 365, is_leap(end_date%year)) - end_date%doy
    sim_length = sim_length - (start_buffer + end_buffer)
end function get_sim_length

! returns .true. when input year is a leap year
pure function is_leap(year) result(is_a_leap_year)
    integer, intent(in) :: year
    logical :: is_a_leap_year
    is_a_leap_year = mod(year, 4) == 0 .and. (mod(year, 100) /= 0 .or. mod(year, 400) == 0)
end function is_leap

! updates doy and year to use in the next day of simulation
pure subroutine update_doy(doy, year, warming_up)
    integer, intent(inout) :: doy, year
    logical, intent(in), optional :: warming_up
    logical :: cycle_same_year

    doy = doy + 1

    if (doy == merge(367, 366, is_leap(year))) then
        doy = 1

        cycle_same_year = .false.
        if (present(warming_up)) cycle_same_year = warming_up

        if (.not. cycle_same_year) year = year + 1
    end if
end subroutine update_doy

pure function get_date_string(year, in_doy) result(date_str)
    integer, intent(in) :: year, in_doy
    character(len=10) :: date_str
    integer :: month, day, days_in_month(12), doy

    days_in_month = [31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31]
    doy = in_doy ! in intent(in)
    ! Adjust February for leap years
    if (is_leap(year)) days_in_month(2) = 29
    ! Find the month and day
    month = 1
    do while (doy > days_in_month(month))
        doy = doy - days_in_month(month)
        month = month + 1
    end do
    day = doy

    write(date_str, '(I4, "-", I2.2, "-", I2.2)') year, month, day ! yyyy-mm-dd, as defined by ISO8601
end function get_date_string

! builds an array of dates (yyyy-mm-dd) for n days, starting from start_date.
pure function build_date_strings(start_date, n_days) result(date_strings)
    type(date_type), intent(in) :: start_date
    integer, intent(in) :: n_days
    character(len=10), allocatable :: date_strings(:)

    integer :: d, doy, year

    allocate(date_strings(n_days))
    doy = start_date%doy
    year = start_date%year

    do d = 1, n_days
        date_strings(d) = get_date_string(year, doy)
        call update_doy(doy, year)
    end do
end function build_date_strings

pure function get_daylight_hrs(doy, latitude) result(dhl)
    integer, intent(in) :: doy
    real(rk), intent(in) :: latitude
    real(rk) :: phi, delta, omega_s, dhl

    phi = pi / 180 * latitude                      ! latitude [rad],          FAO56: eq. 22 pag 46
    delta = 0.409 * sin(2 * pi / 365 * doy - 1.39) ! solar declination,       FAO56: eq. 24 pag 46 ! note: FAO56 confirms that 365 is to be used, regardless of leap years
    omega_s = acos(-tan(phi) * tan(delta))         ! sunset hour angle [rad], FAO56: eq. 25 pag 46
    dhl = 24 / pi * omega_s                        ! daylight hours,          FAO56: eq. 34 pag 48
end function get_daylight_hrs

! Distribute a daily ET0 total (d_et0) into 24 hourly values using
! a normal-PDF shape over all 24 hours, then normalize to conserve d_et0.
pure function to_hourly_et0(h_et0, dlh) result(h_et0_24)
    real(rk), intent(in) :: h_et0 ! daily total ET0
    real(rk), intent(in) :: dlh ! daylight hours today
    real(rk), dimension(24) :: h_et0_24, weight
    real(rk) :: mu, sigma, t, tot_w
    integer  :: i

    mu = 12._rk ! peak hour (12.5 in v2; here we use 12 since we use the midpoint of each hour when calculating the weights)
    sigma = dlh / 5.0_rk ! arbitrary value to control spread of the distribution. v2's default is 5;
                         ! a higher value would make the distribution more uniform, a lower value would make it more peaked around the middle of the day.
                         ! todo: consider exposing this as a parameter.

    do i = 1, 24
        t = real(i, rk) - 0.5_rk ! midpoint of hour (0.5, 1.5, ..., 23.5)
        weight(i) = (1.0_rk / sqrt(2._rk*pi*sigma**2._rk)) * exp( -((t-mu)**2._rk) / (2._rk*sigma**2._rk) )
    end do

    tot_w = sum(weight)
    if (tot_w > 0.0_rk) then
        weight = weight / tot_w
        h_et0_24 = h_et0 * weight
    end if
end function to_hourly_et0

pure function to_hourly_rain(h_rain) result(h_rain_24)
    real(rk), intent(in) :: h_rain
    real(rk), dimension(24) :: h_rain_24
    h_rain_24 = h_rain / 24
end function to_hourly_rain

pure function add_days(dt, n_days) result(new_date)
    type(date_type), intent(in) :: dt
    integer, intent(in) :: n_days
    type(date_type) :: new_date
    integer :: i, days_in_month(12)
    new_date = dt

    if (n_days >= 0) then ! adds days
        do i = 1, n_days
            ! Update days in month for leap years
            days_in_month = [31,28,31,30,31,30,31,31,30,31,30,31]
            if (is_leap(new_date%year)) days_in_month(2) = 29
            new_date%day = new_date%day + 1
            if (new_date%day > days_in_month(new_date%month)) then
                new_date%day = 1
                new_date%month = new_date%month + 1
                if (new_date%month > 12) then
                    new_date%month = 1
                    new_date%year = new_date%year + 1
                end if
            end if
        end do
    else                   ! subtracts days
        do i = 1, -n_days
            new_date%day = new_date%day - 1
            if (new_date%day < 1) then
                new_date%month = new_date%month - 1
                if (new_date%month < 1) then
                    new_date%month = 12
                    new_date%year = new_date%year - 1
                end if
                days_in_month = [31,28,31,30,31,30,31,31,30,31,30,31]
                if (is_leap(new_date%year)) days_in_month(2) = 29
                new_date%day = days_in_month(new_date%month)
            end if
        end do
    end if

    call fill_date(new_date) ! updates doy and weekday aswell
end function add_days

end module mod_spacetime
