module mod_timing
use mod_utility, only: rk
implicit none
private

real(rk), public :: consult_decision_table_time_s = 0._rk
real(rk), public :: iterate_profile_balance_time_s = 0._rk
real(rk), public :: prepare_picard_iteration_time_s = 0._rk
real(rk), public :: advance_globalized_picard_step_time_s = 0._rk
real(rk), public :: build_hydraulic_state_from_psi_time_s = 0._rk
real(rk), public :: build_face_fluxes_from_state_time_s = 0._rk
real(rk), public :: solve_tridiagonal_time_s = 0._rk

public :: reset_runtime_timers, timer_start, timer_stop_add, percent_string

contains

subroutine reset_runtime_timers()
    consult_decision_table_time_s = 0._rk
    iterate_profile_balance_time_s = 0._rk
    prepare_picard_iteration_time_s = 0._rk
    advance_globalized_picard_step_time_s = 0._rk
    build_hydraulic_state_from_psi_time_s = 0._rk
    build_face_fluxes_from_state_time_s = 0._rk
    solve_tridiagonal_time_s = 0._rk
end subroutine reset_runtime_timers

subroutine timer_start(clock_count)
    integer(kind=8), intent(out) :: clock_count

    call system_clock(clock_count)
end subroutine timer_start

subroutine timer_stop_add(clock_start, elapsed_s)
    integer(kind=8), intent(in) :: clock_start
    real(rk), intent(inout) :: elapsed_s

    integer(kind=8) :: clock_end, clock_rate

    call system_clock(clock_end, count_rate=clock_rate)
    if (clock_rate > 0_8) then
        elapsed_s = elapsed_s + real(clock_end - clock_start, rk) / real(clock_rate, rk)
    end if
end subroutine timer_stop_add

pure function percent_string(part_s, total_s) result(s)
    real(rk), intent(in) :: part_s, total_s
    character(len=16) :: s
    real(rk) :: pct

    if (total_s > 0._rk) then
        pct = 100._rk * part_s / total_s
    else
        pct = 0._rk
    end if

    write(s, '(F6.2," %")') pct
    s = adjustl(s)
end function percent_string

end module mod_timing
