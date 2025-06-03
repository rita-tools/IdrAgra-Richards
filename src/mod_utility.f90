module mod_utility
use, intrinsic :: iso_fortran_env, only: real32, real64, real128
implicit none
private
public :: rk, no_value, itoa, ftoa, proportion, add_padding, get_moving_mean, pi, cumsum

! NOTE! Make sure to "make cleanall" after changing precision.
! rk: real kind. Keep code tighter. Precision is switched here (todo: add a flag to options?)
!integer, parameter :: rk = real32 ! former 'kind(1.0)'
integer, parameter :: rk = real64 ! former 'kind(1.0D0)'
!integer, parameter :: rk = real128

real(rk), parameter :: no_value = -9999.0 ! useful in merge() statements when arguments "must be the same type and kind"
real(rk), parameter :: pi = 3.1415926535897932384626433832795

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

! c = a /(a + b)
pure function proportion(a, b) result(c)
    real(rk), intent(in) :: a, b
    real(rk) :: c, tot
    tot = a + b
    if (tot == 0) then
        c = 0 ! avoids 0/0 errors
    else
        c = a / tot
    end if
end function proportion

! e.g. add_padding([2, 3, 4, 5], 2) returns [2, 3, 2, 3, 4, 5, 4, 5]
pure function add_padding(og_array, window) result (new_array)
    real(rk), dimension(:), intent(in) :: og_array
    Integer, intent(in) :: window
    real(rk), dimension(:), allocatable :: new_array
    integer :: og_size, new_size, win

    ! init new array
    og_size = size(og_array) ! originally ubound(og_array, 1) (there should be no difference if og_array is 1-indexed)
    win = window ! win can be modified; window can't due to intent(in)
    if (og_size < win) then
        win = og_size
    end if
    new_size = win + og_size + win
    allocate(new_array(new_size))

    ! copy values
    new_array(1:win) = og_array(1:win) ! copy the first part
    new_array(new_size - win + 1 : new_size) = og_array(og_size - win + 1 : og_size) ! copy the last part
    new_array(win + 1 : new_size - win) = og_array(:)
end function

! from cropcoeff_v4
pure function get_moving_mean(values, width) result(mov_mean)
    ! n = number of values before and after the target
    real(rk), intent(in) :: values(:)
    integer, intent(in) :: width
    real(rk) ::  mov_mean(size(values))
    real(rk), allocatable :: aTemp(:), tailCount(:), diff(:), aMeanTemp(:)
    integer :: newLen, origLen, after, before, i
    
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

end module mod_utility