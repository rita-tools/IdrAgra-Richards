! This module contains procedures related to daytime calculations, leap years, ...
! they are either space- (geographic location) or time- dependant

module mod_spacetime
implicit none
private
public :: get_sim_length, is_leap

contains

! for each year of simulation, sums 365 (366 if leap year) to sim_length. 
! treats all years as full-years (365/366 days), and corrects for mid-year start/end dates at the end.
function get_sim_length(start_year, start_doy, end_year, end_doy) result(sim_length)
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
logical function is_leap(year) result(result)
    integer, intent(in) :: year
    result = mod(year, 4) == 0 .and.                      &
    &        (mod(year, 100) /= 0 .or. mod(year, 400) == 0)
end function is_leap

end module mod_spacetime