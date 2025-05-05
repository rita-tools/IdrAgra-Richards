module mod_utility
use, intrinsic :: iso_fortran_env, only: real32, real64, real128
implicit none
private
public :: rk, no_value

! Symbolic names for kind types of single- and double-precision reals. Keep code tighter.
!integer, parameter :: rk = real32 ! former 'kind(1.0)'
integer, parameter :: rk = real64 ! former 'kind(1.0D0)' ! using real64 and 128 leads to dramatic changes in evaporation! todo: investigate! try increasing precision by one digit at a time
!integer, parameter :: rk = real128

real(rk), parameter :: no_value = -9999.0 ! useful in merge() statements when arguments "must be the same type and kind"

end module mod_utility