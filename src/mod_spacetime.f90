! This module contains procedures related to daytime calculations, leap years, ...
! they are either space- (geographic location) or time- dependant

module mod_spacetime
use mod_utility, only: rk
implicit none
private
public :: get_sim_length, is_leap, get_date_string, update_doy, to_hourly_et0, to_hourly_rain


contains

! for each year of simulation, sums 365 (366 if leap year) to sim_length. 
! treats all years as full-years (365/366 days), and corrects for mid-year start/end dates at the end.
pure function get_sim_length(start_year, start_doy, end_year, end_doy) result(sim_length)
    integer, intent(in) :: start_year, start_doy, end_year, end_doy
    integer :: sim_length
    integer :: start_buffer, end_buffer, year

    sim_length = 0
    do year = start_year, end_year
        sim_length = sim_length + merge(366, 365, is_leap(year))
    end do

    start_buffer = start_doy - 1
    end_buffer = merge(366, 365, is_leap(end_year)) - end_doy
    sim_length = sim_length - (start_buffer + end_buffer)
end function get_sim_length

! returns .true. when input year is a leap year
logical pure function is_leap(year) result(result)
    integer, intent(in) :: year
    result = mod(year, 4) == 0 .and.                      &
    &        (mod(year, 100) /= 0 .or. mod(year, 400) == 0)
end function is_leap

! updates doy and year to use in the next day of simulation
pure subroutine update_doy(doy, year)
    integer, intent(inout) :: doy, year
    doy = doy + 1
    if (doy == merge(367, 366, is_leap(year))) then
        doy = 1
        year = year + 1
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
    &     0.00546749,&
    &     0.018271901,&
    &     0.04046744,&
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

end module mod_spacetime