module mod_irrigation
use mod_utility, only: rk, ftoa
use mod_databases, only: irr_db, soil_db, crop_db
use mod_settings, only: options, arg
use mod_et, only: distribute_et, fao56_eq72, adjust_p
use mod_decision_tables, only: consult_decision_table
implicit none
private
public :: calc_daily_irrigation

contains

subroutine calc_daily_irrigation(sim_mode, is_growing, method, s_id, date, c, c_id, wind, hum_min, height, kcb, h_et0, &
                                & dtbls_args, et_frac, h_irr, kc_max, p_raw)
    integer, intent(in) :: sim_mode, method, c_id, s_id, c
    logical, intent(in) :: is_growing
    real(rk), intent(in) :: dtbls_args(:), wind, hum_min, height, kcb, h_et0, et_frac(:)
    character(len=10), intent(in) :: date
    real(rk), intent(out) :: h_irr, kc_max, p_raw

    logical :: irrigating = .false.

    ! Calculates always needed variables
    kc_max = fao56_eq72(wind, hum_min, height, kcb)
    p_raw = adjust_p(h_et0, kc_max, kcb, c_id)
    h_irr = 0._rk

    ! Leaves the subroutine if crop doesn't allow irrigation or simulating in no-irrigation mode
    if (.not. crop_db(c_id)%is_irrig .or. sim_mode == 0 .or. .not. is_growing) return

    call consult_decision_table('irrigate', dtbls_args, c, date, irrigating, decision_amount = h_irr, sim_mode = sim_mode, &
                               & c_id = c_id, s_id = s_id, p_raw = p_raw, et_frac = et_frac, irr_method = method    )

    if (.not. irrigating) return

    if (sim_mode == 2) then
        call take_from_sources(h_irr)
    end if
end subroutine

subroutine take_from_sources(h_irr)
    real(rk), intent(in) :: h_irr
    if (.not. arg%verbose) return
    print *, "trying to take irrigation amount", ftoa(h_irr), "from water sources, but this feature is not implemented yet!"
end subroutine take_from_sources

end module mod_irrigation