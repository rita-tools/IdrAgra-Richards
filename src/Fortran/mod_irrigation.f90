module mod_irrigation
use mod_utility, only: rk, ftop, ftoa, no_value, itoa
use mod_logger, only: loge, logw, logi
use mod_databases, only: irr_db, soil_db, crop_db
use mod_settings, only: opts, arg
use mod_et, only: distribute_et, get_kc_max, adjust_p, get_exposed_fraction
use mod_decision_tables, only: consult_decision_table
implicit none
private
public :: calc_daily_irrigation, constrain_irrigation_request

contains

subroutine calc_daily_irrigation(wind, hum_min, h_et0,                              &!<--weather
                                & c_id, height, kc_b,                               &!<--crop
                                & s_id, et_frac, h_lyr, k_expl, fw,                 &!<--soil
                                & sim_mode, method, date, cell, dtbl_args, h_pond,  &!<--other
                                & area_m2, iu_supply_m3,                            &!<--distribution
                                & h_irr, kc_max, p_raw, fe                          )!<--outputs
    integer, intent(in) :: sim_mode, method, c_id, s_id, cell
    real(rk), intent(in) :: dtbl_args(:), wind, hum_min, height, kc_b, h_et0, et_frac(:), h_lyr(:), k_expl(:), fw, area_m2
    character(len=10), intent(in) :: date
    real(rk), intent(inout) :: h_pond
    real(rk), intent(inout) :: iu_supply_m3
    real(rk), intent(out) :: h_irr, kc_max, p_raw, fe

    real(rk) :: t_target, h_pond_target, few, demanded_m3
    logical :: irrigating

    ! Calculates always needed variables
    kc_max = get_kc_max(wind, hum_min, height, kc_b)
    fe = get_exposed_fraction(kc_max, kc_b, height)
    few = min(fe, fw) ! note that, here, fw refers to the day before
    p_raw = adjust_p(h_et0, kc_max, kc_b, c_id, few)

    ! Leaves the subroutine if crop doesn't allow irrigation, simulating in no-irrigation mode, IU doesn't have any supply
    if (.not. crop_db(c_id)%is_irrig .or. sim_mode == 0 .or. iu_supply_m3 <= 0._rk) then
        h_irr = 0._rk
        return
    end if

    call consult_decision_table('irrigate', dtbl_args, cell, date, irrigating, out1=h_irr, out2=t_target, out3=h_pond_target, &
                               & c_id=c_id, s_id=s_id, p_raw=p_raw, et_frac=et_frac, irr_method=method                        )

    ! Leaves the subroutine if irrigation is not triggered
    if (.not. irrigating) then
        if (h_irr == no_value) h_irr = 0._rk
        return
    end if
    if (t_target == no_value .and. h_pond_target == no_value .and. h_irr == no_value) then
        call logw("irrigation was triggered in decision table, but no target theta, pond height or irrigation amount &
                 &was specified. Irrigation will not be performed. Please doublecheck your decision table.", date    )
        h_irr = 0._rk
        return
    end if

    ! If the decision table returns t_target or h_pond_target, convert them to an h_irr value
    if (t_target /= no_value .and. h_pond_target /= no_value) then
        call logw("both target theta and target pond height found in decision table. Target pond height will be used.", date)
        t_target = no_value
    end if
    if (t_target /= no_value) then
        if (h_irr /= no_value) call logw("both irrigation amount and target theta found in table. &
                                        &Target theta will be used.", date                        )
        h_irr = reach_target_theta(t_target, h_lyr, k_expl, s_id, date)
    end if
    if (h_pond_target /= no_value) then
        if (h_irr /= no_value) call logw("both irrigation amount and target pond height found in table. &
                                        &Target pond height will be used.", date                        )
        h_irr = soil_db(s_id)%thickness(1) * soil_db(s_id)%t_sat(1) - h_lyr(1) + max(h_pond_target - h_pond, 0._rk)
    end if

    ! corrects for irrigation efficiency
    h_irr = h_irr / irr_db(method)%eff

    ! Constrains based on available water supply
    if (opts%use_water_availability) then
        demanded_m3 = min(h_irr * area_m2 / 1000._rk, iu_supply_m3)
        iu_supply_m3 = iu_supply_m3 - demanded_m3
        h_irr = demanded_m3 * 1000._rk / area_m2
    end if

end subroutine calc_daily_irrigation

function reach_target_theta(t_target, h_lyr, k_expl, s_id, date) result(h_needed)
    real(rk), intent(in) :: t_target
    real(rk), intent(in) :: h_lyr(:), k_expl(:)
    integer, intent(in) :: s_id
    character(len=10), intent(in) :: date

    real(rk) :: h_needed, h_target_i, h_deficit_i
    integer :: i

    h_needed = 0._rk
    do i = 1, size(h_lyr)
        h_target_i = t_target * soil_db(s_id)%thickness(i)
        h_deficit_i = h_target_i - h_lyr(i)
        h_needed = h_needed + h_deficit_i * k_expl(i) ! non-explored depths are ignored
    end do
    ! todo: check if we also need to correct for irrigation efficiency or other losses

    if (h_needed < 0) then
        call logw("target theta for irrigation ("//ftoa(t_target)//") is lower than current theta! Irrigation will not &
                 & be performed. Please doublecheck your decision table. Soil id:"//itoa(s_id), date) ! todo add cell
        h_needed = 0._rk
    end if
end function reach_target_theta

subroutine constrain_irrigation_request(h_irr, area_m2, turn_allowed, iu_supply_m3)
    real(rk), intent(inout) :: h_irr
    real(rk), intent(in) :: area_m2
    logical, intent(in), optional :: turn_allowed
    real(rk), intent(inout), optional :: iu_supply_m3

    real(rk) :: requested_m3

    if (h_irr <= 0._rk) return

    ! If turn mode is on and the cell is not in turn, cancels irrigation (todo: eventually move this check to before irrigation demand calculation)
    if (opts%use_irrigation_turns .and. present(turn_allowed)) then
        if (.not. turn_allowed) then
            h_irr = 0._rk
            return
        end if
    end if

    ! If network mode is on and the irrigation unit doesn't have enough water to satisfy the request, constrains irrigation to availability
    if (opts%use_water_availability .and. present(iu_supply_m3)) then
        requested_m3 = h_irr * area_m2 / 1000._rk
        if (requested_m3 > iu_supply_m3) then
            h_irr = 0._rk
        else
            iu_supply_m3 = iu_supply_m3 - requested_m3
        end if
    end if
end subroutine constrain_irrigation_request

end module mod_irrigation
