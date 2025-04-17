module mod_utility
use, intrinsic :: iso_fortran_env, only: real32
implicit none
private
public :: rk

! Symbolic names for kind types of single- and double-precision reals. Keep code tighter.
integer, parameter :: rk = real32 ! former 'kind(1.0)'
!integer, parameter :: dp = real64 ! former 'kind(1.0D0)'

end module mod_utility