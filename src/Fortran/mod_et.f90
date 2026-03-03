module mod_et
use mod_soil, only: soil_layer_status
use mod_settings, only: pars
use mod_utility, only: rk, itop, ftop, itoa, ftoa
use mod_databases, only: soil_db, crop_db, irr_db
use mod_logger, only: loge, logw, logi
implicit none
private
public :: distribute_et, calculate_stress, evaporate, get_wet_fraction, get_kc_max &
        & , get_exposed_fraction, adjust_p

contains

! Sets the daily p_raw value, adjusting the crop parameter value according to daily et
pure function adjust_p(h_et0, kc_max, kc_b, c_id, few) result(p)
    real(rk), intent(in) :: h_et0, kc_max, kc_b, few
    integer, intent(in) :: c_id
    real(rk) :: p, h_t_pot, h_e_pot

    ! calculates daily evapotranspiration assuming unlimited water availability
    h_t_pot = kc_b * h_et0
    h_e_pot = (kc_max - kc_b) * h_et0 * few ! for evaporation to be considered entirely "potential", it should not reduced when few < 1.
                                            ! While FAO56 is ambiguous in this regard (see early chapter 8), it makes it sound like
                                            ! p's adjustment only depends on weather (hot-dry weather --> plants stressed earlier)
                                            ! On the other hand, few does have an effect on the field's micro-climate.
                                            ! Todo: figure this out once and for all!
    p = max(0.1_rk, min(0.8_rk, crop_db(c_id)%p_raw + 0.04_rk * (5._rk- (h_e_pot + h_t_pot))))
end function adjust_p

! if a precipitation/irrigation event is due, updates the wetted soil fraction for said event.
! todo: allen et al. (2005) suggests a new approach for calculating fw
pure function get_wet_fraction(fw_old, h_pond, h_rain, h_irr, irr_method) result (fw_new)
    real(rk), intent(in) :: fw_old, h_pond, h_rain, h_irr
    integer, intent(in) :: irr_method
    real(rk) :: fw_new, h_eff_rain

    h_eff_rain = max(0._rk, h_rain - pars%signif_rain)

    if (h_pond > 0) then
        fw_new = 1._rk

    else if (h_eff_rain > 0 .and. h_irr > 0) then ! weighted average, as suggested by FAO56
        fw_new = (h_eff_rain * 1._rk + h_irr * irr_db(irr_method)%fw) / (h_eff_rain + h_irr)

    else if (h_eff_rain > 0 .and. h_irr == 0) then
        fw_new = 1._rk

    else if (h_eff_rain == 0 .and. h_irr > 0) then
        fw_new = irr_db(irr_method)%fw ! with trickle irrigation, fw actually varies with irrigation amount and soil type - https://doi.org/10.2166/ws.2020.005
                                       ! todo: consider implementing.

    else ! No rain or irrigation, and no ponding
        fw_new = fw_old ! todo: consider reducing fw gradually after a rain event if fw_irr is < 1 (see IdrAgra_v2)
                        !       (or not: is fw supposed to represent the currently wetted fraction, or rather the potentially wetted fraction after an irrigation/rain event?)

    end if
end function get_wet_fraction

!estimates kc_max for the day
pure function get_kc_max(wind, hum_min, height, kc_b) result(kc_max)
    real(rk), intent(in) :: wind, hum_min, height, kc_b
    real(rk) :: kc_max1, kc_max2, kc_max

    ! Reference: FAO56, eq. 72
    kc_max1 = 1.2_rk + (0.04_rk * (wind - 2._rk) - 0.004_rk * (hum_min - 45._rk)) * ((height / 3._rk)**0.3_rk)
    kc_max2 = kc_b + 0.05_rk
    kc_max = max(kc_max1, kc_max2)
end function get_kc_max

! estimates fe based on FAO56 approach
pure function get_exposed_fraction(kc_max, kc_b, h) result(f_exposed)
    real(rk), intent(in) :: kc_max, kc_b, h
    real(rk) :: f_exposed, kc_min, f_covered
    kc_min = pars%kc_min

    ! FAO 56 eq. 76. Sometimes results are unrealistic (too low) future: verify goodness + alternatives.
    f_covered = max(0._rk, min(1._rk, ((kc_b - kc_min)/(kc_max - kc_min))**(1._rk + 0.5_rk*h)))
    f_exposed = 1._rk - f_covered ! todo: in Allen et al. (2005) it is stated that f_exposed should, "for numerical stability, have limits of [0.01–1]". Implement? Same for wet fraction.
end function get_exposed_fraction

! todo: review everything
pure function evaporate(kc_b, h_lyr, few, id, kc_max, h_et0) result(h_e)
    real(rk), intent(in) :: kc_b, h_lyr, kc_max, h_et0, few
    integer, intent(in) :: id
    real(rk) :: h_e, kr, t_fc, t_res, thickness, ke, tew, rew, h_de, h_fc
    ! REW and TEW follow FAO 56 definition. Unlike in v2, they DO NOT represent the total water content at a certain humidity.
    ! To avoid confusion, here the "h_" prefix is omitted (as in FAO56), although in both cases the unit is mm of water.
    thickness = soil_db(id)%thickness(1)
    t_fc = soil_db(id)%t_fc(1)
    t_res = soil_db(id)%t_res(1)
    tew = (t_fc - t_res) * thickness ! v2 used 0.5*t_wp instead of t_res (following FAO's approach, but that's just because FAO56 assumes we don't have t_res) (FAO56 eq. 73)
                                     ! if t_res>0.5*t_wp, using t_res ensures evaporation doesn't happen below residual water content.
    rew = tew * 0.4                                   ! IdrAgra_v2 approach. todo? doublecheck
!    rew = -0.0108 * TEW ** 2 + 0.9227 * TEW - 4.4699 ! IdrAgraTools approach. Source? Consider implementing.
    h_fc = t_fc * thickness

    if (h_lyr >= h_fc - rew) then
        kr = 1.0
    else if (h_lyr > h_fc - tew) then
        h_de = h_fc - h_lyr ! depletion from field capacity
        kr = (tew - h_de)/(tew - rew) ! FAO 56 eq. 74
    else ! tew completely depleted
        kr = 0.0
    end if

!    ke = min(kr * (kc_max - kcb), few * kc_max) ! FAO56 eq. 71.
    ke = kr * (kc_max - kc_b) * few ! IdrAgra_v2 approach (todo: verify the logic behind this - is this better than FAO56?)
    h_e = ke * h_et0
end function evaporate

! For each layer, calculates:
    ! 1. the fraction of its thickness that is explored by the roots (lyr%k_expl)
    ! 2. the fraction of the daily ET that should be extracted from that layer (lyr%et_frac)
subroutine distribute_et(root_z_m, c_id, s_id, date, cell, lyr, t_average)
    real(rk), intent(in) :: root_z_m ! root length in meters
    integer, intent(in) :: c_id, s_id, cell
    character(len=10), intent(in) :: date
    type(soil_layer_status), intent(inout) :: lyr(:)
    real(rk), intent(out) :: t_average
    real(rk) :: root_z, depth, sum_w
    real(rk), allocatable :: w(:)
    integer :: i
    logical, save :: warned = .false.

    lyr(:)%k_expl = 0.0 ! resets k_expl for all layers
    root_z = root_z_m * 1000._rk! m to mm

    if (root_z == 0._rk) then
        lyr(:)%et_frac = 0.0
        return ! exits early if no crop is growing
    end if

    allocate(w(size(lyr)))
    w(:) = 0.0
    depth = 0.0
    sum_w = 0.0

    do i = 1, size(lyr)
        depth = depth + soil_db(s_id)%thickness(i)
        if (depth >= root_z) then
            lyr(i)%k_expl = 1._rk - (depth - root_z) / soil_db(s_id)%thickness(i) ! partially explored layer
        else
            lyr(i)%k_expl = 1._rk                                                 ! fully explored layer(s)
        end if
        w(i) = get_weight(c_id, depth, soil_db(s_id)%thickness(i), lyr(i)%k_expl)
        sum_w = sum_w + w(i)
        if (depth >= root_z) exit
    end do
    if (depth < root_z .and. .not. warned) then
        call logw("root depth ("//ftoa(root_z)//" mm) exceeds total soil depth ("//ftoa(depth)//" mm). Root depth will be &
                 &set equal to soil depth for the day. Further instances of this warning will not be printed.", date, cell)
        warned = .true. ! prints this warning only once per simulation, to keep terminal tidy
    end if
    t_average = 0._rk
    do i = 1, size(lyr)
        lyr(i)%et_frac = w(i) / sum_w
        t_average = t_average + lyr(i)%et_frac * lyr(i)%h_ / soil_db(s_id)%thickness(i)
    end do
    deallocate (w)
end subroutine distribute_et

! Used in distribute_et (above). Gives different layers different weights in ET distribution,
! , based on average depth (through root_distrib parameter), exploration fraction, and thickness
pure function get_weight(c_id, depth, thickness, k_expl) result(w)
    real(rk), intent(in) :: depth, thickness, k_expl
    integer, intent(in) :: c_id
    real(rk) :: w, avg_lay_depth
    avg_lay_depth = depth - thickness / 2._rk! depth of the layer's center. todo: change approach:
                                            ! this works, but leads to unrealistic scenarios, like
                                            ! lyr(1)%et increasing when decreasing to lyr(2)%thickness (even if root is in lyr(3))
    w = exp(-crop_db(c_id)%root_distrib * sqrt(avg_lay_depth)) * thickness * k_expl
end function get_weight

! calculates stress by
!   - 1. calculating RAW (p varies according to total et)
!   - 2. comparing it with the current water content of each layer
! Note that p_raw adustment affects all layers equally, while depletion is layer-specific.
!TODO: should we allow other layers to compensate for layer-specific stress?
pure function calculate_stress(h_, k_expl, s_id, lyr_n, p) result(k_stress)
    real(rk), intent(in) :: h_, k_expl, p
    integer, intent(in) :: s_id, lyr_n

    real(rk) :: k_stress, dry_stress, wet_stress, h_fc, h_wp, raw, taw, lay_depletion

    h_fc = soil_db(s_id)%t_fc(lyr_n) * soil_db(s_id)%thickness(lyr_n)
    h_wp = soil_db(s_id)%t_wp(lyr_n) * soil_db(s_id)%thickness(lyr_n)

    taw = (h_fc - h_wp) * k_expl ! FAO 56 eq. 82 re-elaborated to account for soil layers ! todo: double-check whether we actually want this reduction and if it's sensible
    raw = p * taw ! FAO 56 eq. 83
    if (h_ <= h_wp) then
        dry_stress = 0 ! max stress (no transpiration)
    else if (h_ >= h_fc - raw) then
        dry_stress = 1 ! no stress
    else
        lay_depletion = (h_fc - h_) * k_expl
        dry_stress = (taw - lay_depletion) / (taw - raw) ! FAO 56 eq. 84
        ! todo: how to deal with rice? FAO's "p" refers to saturation instead of TAW
    end if
    wet_stress = 999  ! todo implement waterlogging stress
    k_stress = min (dry_stress, wet_stress)
end function calculate_stress

end module mod_et