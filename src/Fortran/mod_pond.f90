module mod_pond
use mod_databases, only: irr_db
use mod_decision_tables, only: consult_decision_table
use mod_logger, only: loge, logw, logi
use mod_settings, only: pars, opts
use mod_utility, only: rk, no_value, ftop, positive
implicit none
private
public :: initialize_pond_thresholds, update_pond_evap, get_active_pond_threshold, drain_pond_prescribed, drain_pond_excess

real(rk), allocatable :: permanent_pond_threshold(:)

contains

subroutine initialize_pond_thresholds(tot_cells)
    integer, intent(in) :: tot_cells

    if (allocated(permanent_pond_threshold)) deallocate(permanent_pond_threshold)
    allocate(permanent_pond_threshold(max(1, tot_cells)))
    permanent_pond_threshold(:) = no_value
end subroutine initialize_pond_thresholds

subroutine update_pond_evap(h_pond0, h_pond_mean, h_et0, kc_b, kc_max, few, h_e_pond, h_pond_after_evap, pond_time_frac)

    real(rk), intent(in) :: h_pond0, h_pond_mean, h_et0, kc_b, kc_max, few
    real(rk), intent(out) :: h_e_pond, h_pond_after_evap, pond_time_frac
    real(rk) :: h_e_pot

    if (h_pond_mean <= 0._rk) then
        h_e_pond = 0._rk
        h_pond_after_evap = h_pond0
        pond_time_frac = 0._rk
        return
    end if

    h_e_pot = h_et0 * (kc_max - kc_b) * few

    pond_time_frac = min(1._rk, h_pond_mean / positive(h_e_pot))

    h_e_pond = pond_time_frac * h_e_pot
    h_pond_after_evap = max(0._rk, h_pond0 - h_e_pond)

end subroutine update_pond_evap

subroutine ensure_permanent_pond_threshold_capacity(cell)
    integer, intent(in) :: cell

    integer :: old_size, new_size
    real(rk), allocatable :: tmp(:)

    if (cell <= 0) return

    !$omp critical(pond_threshold_capacity)
    if (.not. allocated(permanent_pond_threshold)) then
        allocate(permanent_pond_threshold(max(cell, opts%tot_cells)))
        permanent_pond_threshold(:) = no_value
    else if (cell > size(permanent_pond_threshold)) then
        old_size = size(permanent_pond_threshold)
        new_size = max(cell, max(opts%tot_cells, 2 * old_size))
        allocate(tmp(new_size))
        tmp(:) = no_value
        tmp(1:old_size) = permanent_pond_threshold(:)
        call move_alloc(tmp, permanent_pond_threshold)
    end if
    !$omp end critical(pond_threshold_capacity)
end subroutine ensure_permanent_pond_threshold_capacity

function get_active_pond_threshold(cell, irr_method) result(h_pond_threshold)
    integer, intent(in) :: cell, irr_method
    real(rk) :: h_pond_threshold

    h_pond_threshold = merge(irr_db(irr_method)%h_pond_max, pars%h_pond_max, irr_db(irr_method)%h_pond_max /= no_value)

    call ensure_permanent_pond_threshold_capacity(cell)
    if (.not. allocated(permanent_pond_threshold)) return

    if (permanent_pond_threshold(cell) /= no_value) then
        h_pond_threshold = permanent_pond_threshold(cell)
    end if
end function get_active_pond_threshold

subroutine drain_pond_prescribed(slope, h_pond, h_drain, h_pond_threshold, dtbl_args, &
                               & cell, date, c_id, s_id, irr_method, et_frac, p_raw   )
    real(rk), intent(in) :: slope, p_raw, dtbl_args(:)
    integer, intent(in) :: cell, c_id, s_id, irr_method
    real(rk), dimension(:), intent(in) :: et_frac
    character(len=10), intent(in) :: date
    real(rk), intent(inout) :: h_pond, h_pond_threshold
    real(rk), intent(out) :: h_drain

    logical :: weir_is_open, weir_is_permanent
    real(rk) :: weir_height, h_drain_cap, is_permanent
    real(rk) :: base_threshold

    h_drain = 0._rk

    call consult_decision_table('drain_pond', dtbl_args, cell, date, weir_is_open, out1=weir_height, out2=h_drain_cap,      &
                              & out3=is_permanent, c_id=c_id, s_id=s_id, irr_method=irr_method, et_frac=et_frac, p_raw=p_raw)
    if (.not. weir_is_open) return

    base_threshold = merge(irr_db(irr_method)%h_pond_max, pars%h_pond_max, irr_db(irr_method)%h_pond_max /= no_value)
    if (weir_height < 0._rk .or. weir_height == no_value .or. weir_height > base_threshold) then
        call loge("Weir height specified in decision table ("//ftop(weir_height)//" mm) is invalid."//&
                & "It must be between 0 and "//ftop(base_threshold)//" mm. Double-check your decision table.", &
                & date, cell)
    end if

    weir_is_permanent = .false.
    if (is_permanent /= no_value) then
        if (is_permanent /= 0._rk .and. is_permanent /= 1._rk) then
            call loge("Permanent-weir flag specified in decision table ("//ftop(is_permanent)//&
                    & ") is invalid. Use 0 for same-day drainage or 1 for a persistent weir height.", date, cell)
        end if
        weir_is_permanent = (is_permanent >= 0.5_rk)
    end if

    h_pond_threshold = weir_height
    if (weir_is_permanent) then
        call ensure_permanent_pond_threshold_capacity(cell)
        permanent_pond_threshold(cell) = weir_height
    end if

    if (h_drain_cap /= no_value) then
        if (h_drain_cap < 0._rk) then
            call loge("Drain cap specified in decision table ("//ftop(h_drain_cap)//" mm) is invalid."//&
                    & "It must be non-negative.", date, cell)
        end if
    end if

    call drain_pond_excess(slope, h_pond_threshold, h_pond, h_drain, h_drain_cap)
end subroutine drain_pond_prescribed

! Drains excess pond water once per hour with a first-order reservoir curve.
! The threshold is a drainage trigger, not a hard cap: excess water decays toward it.
! Slope increases drainage through a Manning/Chezy-style sqrt(S) multiplier.
subroutine drain_pond_excess(slope, h_pond_threshold, h_pond, h_drain, h_drain_cap, is_surface_irrigating)
    real(rk), intent(in) :: slope, h_pond_threshold
    real(rk), intent(inout) :: h_pond
    real(rk), intent(out) :: h_drain
    real(rk), optional, intent(in) :: h_drain_cap
    logical, optional, intent(in) :: is_surface_irrigating

    real(rk) :: h_excess, drain_intensity, drain_fraction, drain_cap

    h_drain = 0._rk
    h_excess = max(0._rk, h_pond - h_pond_threshold)

    ! Tentative solution to reduce runoff during surface irrigation events. Todo: formalize better
    if (present(is_surface_irrigating)) then
        if (is_surface_irrigating) h_excess = max(0._rk, h_pond - max(h_pond_threshold, 150._rk)) ! During surface irrigation events, h_pond_threshold is increased so to virtually eliminate runoff
    end if

    if (h_excess <= 0._rk) return

    drain_intensity = log(2._rk) / pars%pond_excess_half_life * &
                    & (1._rk + pars%pond_drain_slope_factor * sqrt(slope)) ! Slope shortens the half-life of the excess pond water (half-life refers to 0 slope condition).

    drain_fraction = 1._rk - exp(-drain_intensity)
    h_drain = h_excess * drain_fraction

    if (present(h_drain_cap)) then
        drain_cap = h_drain_cap
        if (drain_cap /= no_value) h_drain = min(h_drain, drain_cap)
    end if

    h_pond = h_pond - h_drain
end subroutine drain_pond_excess

end module mod_pond
