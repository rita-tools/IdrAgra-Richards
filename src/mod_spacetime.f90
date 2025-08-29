! This module contains procedures that deal with daytime calculations, leap years, ...
! i.e. things that are either space- (geographic location) or time- related
! todo: consider splitting into mod_datetime and mod_geography
module mod_spacetime
use mod_utility, only: rk, pi, pause_and_stop
implicit none
private
public :: get_sim_length, is_leap, get_date_string, update_doy, to_hourly_et0, to_hourly_rain, date, fill_date, add_days, &
        & get_daylight_hrs_OLD, get_daylight_hrs, parse_date

type date
    integer::day
    integer::month
    integer::year
    integer::doy
    integer::weekday
end type date

! todo: consider adding "days_in_month" as a module-level variable
contains

! Converts an input string (dd/mm/yyyy or mm/dd/yyyy) to a type(date) variable
function parse_date(str, eu_date) result(dt)
    character(len=*), intent(in) :: str
    type(date) :: dt
    logical, intent(in) :: eu_date
    integer :: d, m, y, ios
    if (eu_date) then
        read(str, '(I2,1X,I2,1X,I4)', iostat=ios) d, m, y
    else
        read(str, '(I2,1X,I2,1X,I4)', iostat=ios) m, d, y
    end if

    if (d > 31 .or. m > 12) then
        print *, "Date ", str, " is incompatible with the chosen date format."
        call pause_and_stop
    end if

    dt%day = d
    dt%month = m
    dt%year = y
    call fill_date(dt)
end function parse_date

! calculates doy and weekday from day, month and year
pure subroutine fill_date(dt)
    type(date), intent(inout) :: dt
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
    type(date), intent(in) :: start_date, end_date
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
logical pure function is_leap(year) result(result)
    integer, intent(in) :: year
    result = mod(year, 4) == 0 .and.                      &
    &        (mod(year, 100) /= 0 .or. mod(year, 400) == 0)
end function is_leap

! updates doy and year to use in the next day of simulation
pure subroutine update_doy(doy, year, warming_up)
    integer, intent(inout) :: doy, year
    logical, intent(in), optional :: warming_up
    logical :: cycle_same_year
    cycle_same_year = .false.
    if (present(warming_up)) then
        if (warming_up) cycle_same_year = .true.
    end if

    doy = doy + 1
    if (doy == merge(367, 366, is_leap(year))) then
        doy = 1
        if (.not. cycle_same_year) year = year + 1
    end if
end subroutine update_doy

pure function get_date_string(year, in_doy, eu_date) result(date_str)
    integer, intent(in) :: year, in_doy
    logical, intent(in) :: eu_date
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
    if (eu_date) then
        write(date_str, '(I2.2, "/", I2.2, "/", I4)') day, month, year  ! dd/mm/yyyy
    else
        write(date_str, '(I2.2, "/", I2.2, "/", I4)') month, day, year  ! mm/dd/yyyy
    end if
end function get_date_string

pure function to_hourly_et0(h_et0) result(h_et0_24)
    real(rk), intent(in) :: h_et0
    real(rk), dimension(24) :: h_et0_24
    integer :: i
    real(rk),dimension(24),parameter :: cost_fet0 =  &  ! todo: Reference for these values? Why night-time local peak (3-4 am)?
    &   (/0.001784677,&
    &     0.001640849,&
    &     0.002308392,&
    &     0.002801005,&
    &     0.002505317,&
    &     0.001244509,&
    &     0.00546749, &
    &     0.018271901,&
    &     0.04046744, &
    &     0.074224044,&
    &     0.108566773,&
    &     0.140097667,&
    &     0.166536044,&
    &     0.166524601,&
    &     0.122840875,&
    &     0.072098911,&
    &     0.038270891,&
    &     0.015545331,&
    &     0.006179273,&
    &     0.004320957,&
    &     0.002402308,&
    &     0.002143947,&
    &     0.001850866,&
    &     0.001905931/)
    do i = 1, 24
        h_et0_24(i) = h_et0 * cost_fet0(i)
    end do
end function to_hourly_et0

pure function to_hourly_rain(h_rain) result(h_rain_24)
    real(rk), intent(in) :: h_rain
    real(rk), dimension(24) :: h_rain_24
    h_rain_24 = h_rain / 24
end function to_hourly_rain

pure function add_days(dt, n_days) result(new_date)
    type(date), intent(in) :: dt
    integer, intent(in) :: n_days
    type(date) :: new_date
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

pure function get_daylight_hrs_OLD(doy, latitude) result(dhl)
    integer, intent(in) :: doy(:)
    real(rk), intent(in) :: latitude
    real(rk) :: phi
    real(rk), allocatable :: delta(:), omega_s(:), dhl(:)
    allocate(dhl(size(doy)))

    phi = pi / 180 * latitude  ! latitude [rad], FAO56: eq. 22 pag 46
    delta = 0.409 * sin(2 * pi / 365 * doy - 1.39)  ! solar declination, FAO56: eq. 24 pag 46
    omega_s = acos(-tan(phi) * tan(delta))  ! sunset hour angle [rad], FAO56: eq. 25 pag 46
    dhl = 24 / pi * omega_s  ! daylight hours,  FAO56: eq. 34 pag 48
end function get_daylight_hrs_OLD

pure function get_daylight_hrs(doy, latitude) result(dhl)
    integer, intent(in) :: doy
    real(rk), intent(in) :: latitude
    real(rk) :: phi, delta, omega_s, dhl

    phi = pi / 180 * latitude  ! latitude [rad], FAO56: eq. 22 pag 46
    delta = 0.409 * sin(2 * pi / 365 * doy - 1.39)  ! solar declination, FAO56: eq. 24 pag 46
    omega_s = acos(-tan(phi) * tan(delta))  ! sunset hour angle [rad], FAO56: eq. 25 pag 46
    dhl = 24 / pi * omega_s  ! daylight hours,  FAO56: eq. 34 pag 48
end function get_daylight_hrs

end module mod_spacetime