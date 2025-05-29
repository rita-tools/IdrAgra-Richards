module mod_utility
use, intrinsic :: iso_fortran_env, only: real32, real64, real128
implicit none
private
public :: rk, no_value, itoa, ftoa, proportion

! NOTE! Make sure to "make cleanall" after changing precision.
! rk: real kind. Keep code tighter. Precision is switched here (todo: add a flag to options?)
!integer, parameter :: rk = real32 ! former 'kind(1.0)'
integer, parameter :: rk = real64 ! former 'kind(1.0D0)'
!integer, parameter :: rk = real128

real(rk), parameter :: no_value = -9999.0 ! useful in merge() statements when arguments "must be the same type and kind"

contains

! integer (I) to string (A) conversion
pure function itoa(value) result(string)
    integer, intent(in) :: value
    character(len=:), allocatable :: string
    character(len=32) :: dummy
    write(dummy, '(I0)') value
    string = ' ' // adjustl(trim(dummy)) // ' '
end function itoa

! real (F) to string (A) conversion
pure function ftoa(value) result(string)
    real(rk), intent(in) :: value
    character(len=:), allocatable :: string
    character(len=32) :: dummy
    write(dummy, '(G10.4)') value
    string = ' ' // adjustl(trim(dummy)) // ' '
end function ftoa

pure function proportion(first, second) result(result)
    real(rk), intent(in) :: first, second
    real(rk) :: result, total
    total = first + second
    if (total == 0) then
        result = 0 ! avoids 0/0 errors
    else
        result = first/total
    end if
end function proportion

end module mod_utility