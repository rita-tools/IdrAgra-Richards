module mod_irrigation
use mod_utility, only: rk, ftop, ftoa, no_value, itoa
use mod_logger, only: loge, logw, logi
use mod_databases, only: irr_db, soil_db, crop_db
use mod_settings, only: opts, arg
use mod_spacetime, only: date_type, doy_in_year, date_to_ordinal
use mod_et, only: distribute_et, get_kc_max, adjust_p, get_exposed_fraction
use mod_decision_tables, only: consult_decision_table
implicit none
private
public :: calc_daily_irrigation, is_in_irrigation_season

contains

subroutine calc_daily_irrigation(wind, hum_min, temp_avg, h_et0,                      &!<--weather
                                & c_id, height, kc_b,                                 &!<--crop
                                & s_id, et_frac, h_lyr, k_expl, fw,                   &!<--soil
                                & method, date, cell_id, dtbl_args, h_pond, appl_eff, &!<--other
                                & area_m2, iu_supply_m3, is_in_turn,                  &!<--distribution
                                & h_irr, kc_max, p_raw, fe                            )!<--outputs
    integer, intent(in) :: method, c_id, s_id, cell_id
    real(rk), intent(in) :: dtbl_args(:), et_frac(:), h_lyr(:), k_expl(:)
    real(rk), intent(in) :: wind, hum_min, temp_avg, height, kc_b, h_et0, fw, area_m2, appl_eff
    character(len=10), intent(in) :: date
    real(rk), intent(inout) :: h_pond
    real(rk), intent(inout), optional :: iu_supply_m3
    logical, intent(in), optional :: is_in_turn
    real(rk), intent(out) :: h_irr, kc_max, p_raw, fe

    real(rk) :: h_fixed, t_target, h_pond_target, few, demanded_m3
    logical :: irrigating

    ! Calculates always needed variables
    kc_max = get_kc_max(wind, hum_min, height, kc_b)
    fe = get_exposed_fraction(kc_max, kc_b, height)
    few = min(fe, fw) ! note that, here, fw refers to the day before
    p_raw = adjust_p(h_et0, kc_max, kc_b, c_id, few)

    ! Leaves the subroutine if crop doesn't allow irrigation or simulating in no-irrigation mode
    if (.not. crop_db(c_id)%is_irrig .or. opts%sim_mode == 0) then
        h_irr = 0._rk
        return
    end if
    if (present(is_in_turn)) then
        if (.not. is_in_turn) then
            h_irr = 0._rk
            return
        end if
    end if
    if (opts%use_water_availability) then
        if (.not. present(iu_supply_m3)) then
            h_irr = 0._rk
            return
        end if
        if (iu_supply_m3 <= 0._rk) then
            h_irr = 0._rk
            return
        end if
    end if

    call consult_decision_table('irrigate', dtbl_args, cell_id, date, irrigating, out1=h_fixed, out2=t_target,           &
                              & out3=h_pond_target, c_id=c_id, s_id=s_id, p_raw=p_raw, et_frac=et_frac, irr_method=method)

    ! Leaves the subroutine if irrigation is not triggered
    if (.not. irrigating) then
        h_irr = 0._rk
        return
    end if

    call warn_if_unexpected_irrigation_instructions(h_fixed, t_target, h_pond_target, cell_id, date)

    if (h_fixed /= no_value) then
        h_irr = apply_fixed_irrigation(h_fixed, method, wind, temp_avg)
    else if (t_target /= no_value) then
        h_irr = reach_target_theta(t_target, h_lyr, k_expl, s_id, date, cell_id, appl_eff)
    else if (h_pond_target /= no_value) then
        h_irr = reach_target_pond(h_pond_target, h_pond, h_lyr, s_id)
    else
        h_irr = 0._rk
    end if

    ! Constrains based on available water supply
    if (opts%use_water_availability .and. present(iu_supply_m3)) then
        demanded_m3 = min(h_irr * area_m2 / 1000._rk, iu_supply_m3)
        iu_supply_m3 = iu_supply_m3 - demanded_m3
        h_irr = demanded_m3 * 1000._rk / area_m2
    end if

end subroutine calc_daily_irrigation

function apply_fixed_irrigation(h_fixed, method, wind, temp_avg) result(h_applied)
    real(rk), intent(in) :: h_fixed
    real(rk), intent(in) :: wind, temp_avg
    integer, intent(in) :: method
    real(rk) :: h_applied, irr_losses

    irr_losses = get_abc_loss_fraction(method, wind, temp_avg)
    h_applied = h_fixed * (1._rk - irr_losses)
end function apply_fixed_irrigation

function reach_target_theta(t_target, h_lyr, k_expl, s_id, date, cell_id, appl_eff) result(h_applied)
    real(rk), intent(in) :: t_target
    real(rk), intent(in) :: h_lyr(:), k_expl(:)
    integer, intent(in) :: s_id
    character(len=10), intent(in) :: date
    integer, intent(in) :: cell_id
    real(rk), intent(in) :: appl_eff

    real(rk) :: h_needed, h_applied, h_target_i, h_deficit_i
    integer :: i

    h_needed = 0._rk
    do i = 1, size(h_lyr)
        h_target_i = t_target * soil_db(s_id)%thickness(i)
        h_deficit_i = h_target_i - h_lyr(i)
        h_needed = h_needed + h_deficit_i * k_expl(i) ! non-explored depths are ignored
    end do

    if (h_needed < 0) then
        call logw("target theta for irrigation ("//ftoa(t_target)//") is lower than current theta! Irrigation will not &
                 & be performed. Please doublecheck your decision table. Soil id:"//itoa(s_id), date, cell_id)
        h_needed = 0._rk
    end if

    h_applied = h_needed / appl_eff
end function reach_target_theta

function reach_target_pond(h_pond_target, h_pond, h_lyr, s_id) result(h_applied)
    real(rk), intent(in) :: h_pond_target, h_pond, h_lyr(:)
    integer, intent(in) :: s_id
    real(rk) :: h_applied

    h_applied = soil_db(s_id)%thickness(1) * soil_db(s_id)%t_sat(1) - h_lyr(1) + max(h_pond_target - h_pond, 0._rk)
    ! todo: decide whether reach target pond should use application efficiency or not. Probably it doesn't need it if triggered often
end function reach_target_pond

! IdrAgra v2 approach to irrigation losses.
function get_abc_loss_fraction(method, wind, temp_avg) result(loss_fraction)
    integer, intent(in) :: method
    real(rk), intent(in) :: wind, temp_avg
    real(rk) :: loss_fraction, loss_pct

    loss_pct = irr_db(method)%loss_a + irr_db(method)%loss_b * wind + irr_db(method)%loss_c * temp_avg
    loss_pct = max(0._rk, loss_pct)
    loss_fraction = min(1._rk, loss_pct / 100._rk)
end function get_abc_loss_fraction

subroutine warn_if_unexpected_irrigation_instructions(h_fixed, t_target, h_pond_target, cell_id, date)
    real(rk), intent(in) :: h_fixed, t_target, h_pond_target
    integer, intent(in) :: cell_id
    character(len=10), intent(in) :: date
    integer :: selected_n

    selected_n = count([h_fixed /= no_value, t_target /= no_value, h_pond_target /= no_value])

    if (selected_n == 0) then
        call logw("irrigation was triggered, but no irrigation output was selected. No irrigation will be applied.", &
                & date, cell_id)
    else if (selected_n > 1) then
        call logw("irrigation was triggered with multiple outputs selected. Using the first available output in order: &
                 &fixed amount, target theta, target pond height.", date, cell_id)
    end if
end subroutine warn_if_unexpected_irrigation_instructions

function is_in_irrigation_season(year, doy) result(is_in_season)
    integer, intent(in) :: year, doy
    logical :: is_in_season
    type(date_type) :: current_date
    integer :: start_doy, end_doy, current_ordinal

    if (opts%irr_season_is_recurring) then
        start_doy = doy_in_year(opts%irr_s_start, year)
        end_doy = doy_in_year(opts%irr_s_end, year)

        if (start_doy <= end_doy) then
            is_in_season = doy >= start_doy .and. doy <= end_doy
        else
            is_in_season = doy >= start_doy .or. doy <= end_doy
        end if
    else
        current_date%year = year
        current_date%doy = doy
        current_ordinal = date_to_ordinal(current_date)
        is_in_season = current_ordinal >= date_to_ordinal(opts%irr_s_start) .and. &
                     & current_ordinal <= date_to_ordinal(opts%irr_s_end)
    end if
end function is_in_irrigation_season

end module mod_irrigation
