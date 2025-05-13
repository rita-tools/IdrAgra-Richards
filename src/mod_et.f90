module mod_et
    use mod_initialization, only: soil_layer_status, options, soil_db, crop_db, irr_db
    use mod_utility, only: rk, itoa, ftoa
    implicit none
    private
    public :: distribute_et, calculate_stress, evaporate, evaporate_pond, get_wet_fraction, fao56_eq72, get_exposed_fraction

contains

! if a precipitation/irrigation event is due, updates the wetted soil fraction for said event.
function get_wet_fraction(fw_old, h_pond, h_rain, h_irr, irr_method) result (fw_new)
    real(rk), intent(in) :: fw_old, h_pond, h_rain, h_irr
    integer, intent(in) :: irr_method
    real(rk) :: fw_new
    ! todo: consider reducing fw gradually after a rain event if fw_irr is < 1 (see IdrAgra_v2)
    if (h_pond > 0) then
        fw_new = 1.0
    else if (h_rain > options%param%signif_rain .and. h_irr > 0) then
        ! weighted average, as suggested by FAO56
        fw_new = ((h_rain - options%param%signif_rain)*1 + h_irr*irr_db(irr_method)%fw) / 2 !todo: reduce h_irr by uninfiltrated amount (depends on irrigation method!)
    else if (h_rain > options%param%signif_rain .and. h_irr == 0) then
        fw_new = 1.0
    else if (h_rain < options%param%signif_rain .and. h_irr > 0) then
        fw_new = irr_db(irr_method)%fw ! with trickle irrigation, fw actually varies with irrigation amount and soil type - https://doi.org/10.2166/ws.2020.005
                                       ! todo: consider implementing.
    else ! No rain or irrigation, and no ponding
        fw_new = fw_old
    end if
end function get_wet_fraction

!estimates kc_max for the day
function fao56_eq72(wind, hum_min, height, kcb) result(kc_max)
    real(rk), intent(in) :: wind, hum_min, height, kcb
    real(rk) :: Kc_max1, Kc_max2, kc_max
    Kc_max1 = 1.2 + (0.04 * (wind - 2) - 0.004 * (hum_min - 45)) * ((height / 3)**0.3)
    Kc_max2 = kcb + 0.05
    kc_max = max(Kc_max1, Kc_max2)
end function fao56_eq72

! estimates fe based on FAO56 approach
function get_exposed_fraction(kc_max, kcb, h) result(f_exposed)
    real(rk), intent(in) :: kc_max, kcb, h
    real(rk) :: f_exposed, kc_min, f_covered
    kc_min = options%param%kc_min

    f_covered = max(0.0, min(1.0, ((kcb - kc_min)/(kc_max - kc_min))**(1.0 + 0.5*h))) !FAO 56 eq. 76
    f_exposed = 1 - f_covered
end function get_exposed_fraction

function evaporate(kcb, h_, fe, fw, id, kc_max, h_et0) result(h_e)
    real(rk), intent(in) :: kcb, h_, kc_max, h_et0, fe, fw
    integer, intent(in) :: id
    real(rk) :: h_e, kr, t_fc, t_wp, thickness, ke, tew, rew, h_de, few, h_fc
    ! REW and TEW follow FAO 56 definition. They DO NOT represent the total water content at a certain humidity.
    ! To avoid confusion, here the "h_" prefix is omitted (as in FAO56), although in both cases the unit is mm of water.
    thickness = soil_db(id)%thickness(1)
    t_fc = soil_db(id)%t_fc(1)
    t_wp = soil_db(id)%t_wp(1)
    tew = (t_fc - 0.5*t_wp) * thickness ! todo: consider using t_res instead of 0.5*t_wp
                                        ! currently, if t_res>0.5*t_wp, evaporation happens below residual water content.
    rew = tew * 0.4                                   ! IdrAgra_v2 approach.
!    rew = -0.0108 * TEW ** 2 + 0.9227 * TEW - 4.4699 ! IdrAgraTools approach. Caution! Can lead to rew < 0 in weird soils.
    h_fc = t_fc * thickness

    if (h_ >= h_fc - rew) then
        kr = 1.0
    else if (h_ > h_fc - tew) then
        h_de = h_fc - h_ ! depletion from field capacity
        kr = (tew - h_de)/(tew - rew) ! FAO 56 eq. 74
        !old results use kr = (t_ - t_res) / (t_fc - t_res)
    else ! tew completely depleted
        kr = 0.0
    end if
! v2 approach (its equivalent, just messier because it doesn't use tew)
!    if(h_soil>=h_rew) then    ! (h_rew = h_fc - rew)
!        k_r=1
!    else if(h_soil>=0.5*h_wp)then      ! (h_fc - tew = h_fc - (t_fc - 0.5*t_wp)*thic = 0.5*h_wp)
!        k_r=(h_soil-0.5*h_wp)/(h_rew-0.5*h_wp) 
!            !h_soil-0.5*h_wp = h_ - (h_fc - tew) = tew - h_fc + h_
!            !h_rew-0.5*h_wp = h_fc - rew - (h_fc - tew) = tew - rew
!        ! tew - h_de = tew - (h_fc - h_) = tew - h_fc + h_ --> both kr calculations are equivalent
!    else ! h_soil < 0.5*h_wp
!        k_r=0
!    end if
    few = min(fe, fw) ! FAO56 eq. 75
!    ke = min(kr * (kc_max - kcb), few * kc_max) ! FAO56 eq. 71. few*kc_max represents a maximum due to energy balance
    ke = kr * (kc_max - kcb) * few ! IdrAgra_v2 approach (todo: verify the logic behind this - is this better than FAO56?)
    h_e = ke * h_et0
end function evaporate

! Tentative function for evaporation to be used when h_pond > 0.
function evaporate_pond(h_et0) result(h_e)
    real(rk), intent(in) :: h_et0
    real(rk) :: h_e
    h_e = h_et0  ! TODO implement an actual equation (look into pan evaporation?)
end function evaporate_pond

! For each layer, calculates:
    ! 1. the fraction of its thickness that is explored by the roots (lyr%k_expl)
    ! 2. the fraction of the daily ET that should be extracted from that layer (lyr%et_frac)
subroutine distribute_et(root_z_m, c_id, s_id, date, cell, lyr)
    real(rk), intent(in) :: root_z_m ! root length in meters
    integer, intent(in) :: c_id, s_id, cell
    character(len=10), intent(in) :: date
    type(soil_layer_status), intent(inout) :: lyr(:)
    real(rk) :: root_z, depth, sum_w
    real(rk), allocatable :: w(:)
    integer :: i
    logical, save :: warned = .false.

    lyr(:)%k_expl = 0.0 ! resets k_expl for all layers
    root_z = root_z_m * 1000 ! m to mm

    if (root_z == 0.0) then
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
            lyr(i)%k_expl = 1.0 - (depth - root_z) / soil_db(s_id)%thickness(i) ! partly explored layer
        else
            lyr(i)%k_expl = 1                                                 ! fully explored layer(s)
        end if
        w(i) = get_weight(c_id, depth, soil_db(s_id)%thickness(i), lyr(i)%k_expl)
        sum_w = sum_w + w(i)
        if (depth >= root_z) exit
    end do
    if (depth < root_z .and. .not. warned) then
        print *, date, " - Warning: root depth (", adjustl(trim(ftoa(root_z))), "mm) exceeds total soil depth (", &
                 & adjustl(trim(ftoa(depth))), "mm) in cell", trim(itoa(cell)), &
                 & ". Root depth will be considered equal to soil depth. Further instances of this warning will be ignored."
        warned = .true. ! prints warning only once per simulation, to keep terminal tidy
    end if
    do i = 1, size(lyr)
        lyr(i)%et_frac = w(i) / sum_w
    end do
    deallocate (w)
end subroutine distribute_et

! Used in distribute_et (above). Gives different layers different weights in ET distribution,
! , based on average depth (through root_distrib parameter), exploration fraction, and thickness
function get_weight(c_id, depth, thickness, k_expl) result(w)
    real(rk), intent(in) :: depth, thickness, k_expl
    integer, intent(in) :: c_id
    real(rk) :: w, avg_lay_depth
    avg_lay_depth = depth - thickness / 2   ! depth of the layer's center todo: change approach
                                            ! this works, but leads to unrealistic scenarios like
                                            ! lyr(1)%et increasing when decreasing to lyr(2)%thickness (even if root is in lyr(3))
    w = exp(-crop_db(c_id)%root_distrib * sqrt(avg_lay_depth)) * thickness * k_expl
end function get_weight

! calculates stress by
!   - 1. calculating RAW (p varies according to total et, i.e., uniformly throughout layers)
!   - 2. comparing it with the current water content (layer-dependant)
!TODO: should we allow other layers to compensate for layer-specific stress?
function calculate_stress(lyr, s_id, c_id, lyr_n, et_last_24h) result(k_stress) ! todo make cleaner by passing h_ and k_expl directly
    type(soil_layer_status), intent(in) :: lyr
    integer, intent(in) :: s_id, lyr_n, c_id
    real(rk), intent(in) :: et_last_24h
    real(rk) :: k_stress, dry_stress, wet_stress, t_fc, t_wp, raw, taw, p, thickness, t_sat, lay_depletion, h_fc

    t_sat = soil_db(s_id)%t_sat(lyr_n)
    t_fc = soil_db(s_id)%t_fc(lyr_n)
    t_wp = soil_db(s_id)%t_wp(lyr_n)
    thickness = soil_db(s_id)%thickness(lyr_n)
    p = crop_db(c_id)%p_raw + 0.04*(5.0 - et_last_24h) ! p adjustment (FAO 56 chapter 8)
                                                       ! (RAW decreases in hot-dry weather, i.e. when ET is higher)
    taw = (t_fc - t_wp) * thickness * lyr%k_expl ! FAO 56 eq. 82 re-elaborated to account for soil layers
    raw = max(0.1, min(0.8, p)) * taw            ! FAO 56 eq. 83 (max-min ensures 0.1<=p<=0.8 without modifying the value itself)
    if (lyr%h_ <= t_wp * thickness) then
        dry_stress = 0 ! max stress (no transpiration)
    else if (lyr%h_ >= t_fc * thickness - raw) then
        dry_stress = 1 ! no stress
    else
        h_fc = t_fc * thickness
        lay_depletion = (h_fc - lyr%h_) * lyr%k_expl
        dry_stress = (taw - lay_depletion) / (taw - raw) ! todo: how to deal with rice? FAO's p value refers to saturation instead of TAW
    end if
    wet_stress = 999  ! todo implement waterlogging stress
    k_stress = min (dry_stress, wet_stress)
end function calculate_stress

end module mod_et