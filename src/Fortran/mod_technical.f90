module mod_technical
use, intrinsic :: iso_c_binding
use, intrinsic :: ieee_arithmetic
use, intrinsic :: ieee_exceptions
use, intrinsic :: iso_fortran_env, only: output_unit
implicit none
private
public :: get_cwd, set_halting_policy, os, delimiter, get_os_information, VERSION, c_to_f_string, wait_for_input, &
        & get_work_folder_name, suspend_ieee_halting, restore_ieee_halting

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

subroutine get_work_folder_name(sim_path, folder_name)
    character(len=*), intent(inout) :: sim_path
    character(len=*), intent(out) :: folder_name

    ! Remove trailing slash if present
    if (sim_path(len_trim(sim_path):len_trim(sim_path)) == delimiter) then
        sim_path = sim_path(1:len_trim(sim_path)-1)
    else
        sim_path = sim_path(1:len_trim(sim_path))
    end if
    ! Extract the last part of the path as the folder name
    folder_name = sim_path(scan(adjustl(sim_path), delimiter, back=.true.)+1:)
end subroutine get_work_folder_name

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

! Useful debugging subroutine. Decides on what kind of errors the program should halt
! This should already be handled by compiler flags, but this is more explicit.
subroutine set_halting_policy()
    logical :: ok

    ! Doesn't halt on underflow (allows extremely tiny numbers to just get converted to zero) [--> seeing IEEE_UNDERFLOW_FLAG and IEEE_DENORMAL in the logs is usually normal and not a problem]
    ! For instance, it is normal in percolation calculations to get very small fluxes when the soil is very dry, and we don't want the program to halt because of that.
    if (ieee_support_underflow_control()) call ieee_set_underflow_mode(.false.)  ! .false. = abrupt/FTZ
    ok = ieee_support_halting(ieee_underflow);      if (ok) call ieee_set_halting_mode(ieee_underflow, .false.)

    ! Halts on invalid operations, division by zero and overflow (values becoming too large to be represented)
    ok = ieee_support_halting(ieee_invalid);        if (ok) call ieee_set_halting_mode(ieee_invalid, .true.)
    ok = ieee_support_halting(ieee_divide_by_zero); if (ok) call ieee_set_halting_mode(ieee_divide_by_zero, .true.)
    ok = ieee_support_halting(ieee_overflow);       if (ok) call ieee_set_halting_mode(ieee_overflow, .true.)
end subroutine

subroutine suspend_ieee_halting(halt_invalid, halt_divzero, halt_overflow)
    logical, intent(out) :: halt_invalid, halt_divzero, halt_overflow

    halt_invalid = .false.
    halt_divzero = .false.
    halt_overflow = .false.

    if (ieee_support_halting(ieee_invalid)) then
        call ieee_get_halting_mode(ieee_invalid, halt_invalid)
        call ieee_set_halting_mode(ieee_invalid, .false.)
    end if
    if (ieee_support_halting(ieee_divide_by_zero)) then
        call ieee_get_halting_mode(ieee_divide_by_zero, halt_divzero)
        call ieee_set_halting_mode(ieee_divide_by_zero, .false.)
    end if
    if (ieee_support_halting(ieee_overflow)) then
        call ieee_get_halting_mode(ieee_overflow, halt_overflow)
        call ieee_set_halting_mode(ieee_overflow, .false.)
    end if
end subroutine suspend_ieee_halting

subroutine restore_ieee_halting(halt_invalid, halt_divzero, halt_overflow)
    logical, intent(in) :: halt_invalid, halt_divzero, halt_overflow

    if (ieee_support_flag(ieee_invalid)) call ieee_set_flag(ieee_invalid, .false.)
    if (ieee_support_flag(ieee_divide_by_zero)) call ieee_set_flag(ieee_divide_by_zero, .false.)
    if (ieee_support_flag(ieee_overflow)) call ieee_set_flag(ieee_overflow, .false.)

    if (ieee_support_halting(ieee_invalid)) call ieee_set_halting_mode(ieee_invalid, halt_invalid)
    if (ieee_support_halting(ieee_divide_by_zero)) call ieee_set_halting_mode(ieee_divide_by_zero, halt_divzero)
    if (ieee_support_halting(ieee_overflow)) call ieee_set_halting_mode(ieee_overflow, halt_overflow)
end subroutine restore_ieee_halting

pure function c_to_f_string(carr) result(s)
  use iso_c_binding
    character(kind=c_char), intent(in) :: carr(:)
    integer :: n
    character(len=:), allocatable :: s

    n = findloc(carr, c_null_char, dim=1); if (n==0) n = size(carr)+1
    allocate(character(len=n-1) :: s)
    if (n>1) s = transfer(carr(1:n-1), repeat(' ', n-1))
end function

! Used whenever a “Press any key to continue” is neeeded - works when fortran is called from a different language
subroutine wait_for_input()
    integer :: ios, u
    character(len=:), allocatable :: tty
    character(len=1) :: ch

    write(*,'(A)') 'Press any key if you wish to continue.'
    flush(output_unit)

    if (len(os) == 0) call get_os_information()

    if (index(os(1:len(os)), 'Windows') > 0) then
        tty = 'CONIN$'
    else
        tty = '/dev/tty'
    end if

    open(newunit=u, file=tty, status='old', action='read', iostat=ios)
    if (ios /= 0) return
    read(u, '(A)', iostat=ios) ch
    close(u)
end subroutine wait_for_input

end module mod_technical