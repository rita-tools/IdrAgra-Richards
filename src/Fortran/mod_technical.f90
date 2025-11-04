module mod_technical
use iso_c_binding
use, intrinsic :: ieee_arithmetic
use, intrinsic :: ieee_exceptions
implicit none
private
public :: get_cwd, init_fp, os, delimiter, get_os_information, VERSION, c_to_f_string

interface
    function c_getcwd(buf, size) bind(C, name="getcwd")
        import :: c_char, c_int, c_ptr
        type(c_ptr) :: c_getcwd
        character(c_char), dimension(*), intent(out) :: buf
        integer(c_int), value :: size
    end function c_getcwd
end interface

character(len=7) :: os
character(len=2) :: delimiter

! Github version. Will be set at compilation time (see Makefile).
character(len=*), parameter :: VERSION = "unknown"

contains

function get_cwd() result(path)
    character(len=1024) :: path
    character(kind=c_char), dimension(1024) :: cbuf
    type(c_ptr) :: cptr
    integer :: i

    cptr = c_getcwd(cbuf, 1024_c_int)

    if (.not. c_associated(cptr)) then
        path = 'ERROR: getcwd failed'
    else
        ! Convert C char array to Fortran string
        do i = 1, size(cbuf)
            if (cbuf(i) == c_null_char) exit
            path(i:i) = transfer(cbuf(i), 'a')
        end do
        if (i <= len(path)) path(i:) = ' '
    end if
end function get_cwd

subroutine get_os_information()
    call get_environment_variable("OS", os)
    if (os == "Windows" .or. os == 'W') then
        delimiter = '\\'
    else
        delimiter = '/'
    end if
end subroutine get_os_information

! for debugging (todo: verify if this actually works/is needed)
subroutine init_fp()
  logical :: ok

  ! Flush subnormals to zero (avoid IEEE_DENORMAL noise and make runs consistent)
  if (ieee_support_underflow_control()) call ieee_set_underflow_mode(.false.)  ! .false. = abrupt/FTZ

  ! Don’t halt on underflow (we just flush)
  ok = ieee_support_halting(ieee_underflow); if (ok) call ieee_set_halting_mode(ieee_underflow, .false.)

  ! Trap on the real bugs (keep these during debug)
  ok = ieee_support_halting(ieee_invalid);        if (ok) call ieee_set_halting_mode(ieee_invalid, .true.)
  ok = ieee_support_halting(ieee_divide_by_zero); if (ok) call ieee_set_halting_mode(ieee_divide_by_zero, .true.)
  ok = ieee_support_halting(ieee_overflow);       if (ok) call ieee_set_halting_mode(ieee_overflow, .true.)
end subroutine

pure function c_to_f_string(carr) result(s)
  use iso_c_binding
  character(kind=c_char), intent(in) :: carr(:)
  integer :: n
  character(len=:), allocatable :: s

  n = findloc(carr, c_null_char, dim=1); if (n==0) n = size(carr)+1
  allocate(character(len=n-1) :: s)
  if (n>1) s = transfer(carr(1:n-1), repeat(' ', n-1))
end function

end module mod_technical