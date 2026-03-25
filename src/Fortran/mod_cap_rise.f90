module mod_cap_rise
use mod_databases, only: soil_db, liu_capillary_params
use mod_utility, only: rk, ftop, itop
use mod_logger, only: logw
use mod_soil, only: soil_layer_status
implicit none
private

public :: capillary_rise, distribute_cap_rise

contains

! Capillary rise model reference:
!   Liu, Pereira, Fernando, 2006
!   Fluxes through the bottom boundary of the root zone in silty soils:
!   Parametric approaches to estimate groundwater contribution and percolation
!   Agricultural Water Management 84(2006):27-40
function capillary_rise(root_z, wtable_z, h_et0, h_t_pot, lyr, liu, cell, s_id, &
                      & date, hr) result(h_cap_rise)

    real(rk), intent(in) :: root_z, wtable_z
    real(rk), intent(in) :: h_et0, h_t_pot
    integer, intent(in) :: cell, s_id, hr
    character(len=10), intent(in) :: date
    type(liu_capillary_params), intent(in) :: liu
    type(soil_layer_status), intent(in) :: lyr(:)
    real(rk) :: h_cap_rise, h_cap_pot
    real(rk) :: delta_z, d_z_shift, d_z_crit
    real(rk) :: w_fc_root, w_wp_root, a2, w_crit, w_steady, w_root

    delta_z = wtable_z - root_z
    if (delta_z < 0) then
        call logw("water table seems to be above the root zone depth. This is incompatible with the capillary rise model. "// &
                 & " ensure that the root can't extend into the acquifer.", date, cell, hour=hr)
        h_cap_rise = 0._rk
        return
    end if

    d_z_shift = delta_z + 1._rk

    w_fc_root = sum(lyr(:)%k_expl * soil_db(s_id)%t_fc(:) * soil_db(s_id)%thickness(:))
    w_wp_root = sum(lyr(:)%k_expl * soil_db(s_id)%t_wp(:) * soil_db(s_id)%thickness(:))
    a2 = 1.1_rk * (w_fc_root + w_wp_root) / 2._rk

    w_crit = w_fc_root * d_z_shift**liu%b1
    w_steady = a2 * d_z_shift**liu%b2

    if (h_et0 <= 4._rk / 24._rk) then
        d_z_crit = liu%a3 * h_et0 * 24._rk + liu%b3
    else
        d_z_crit = liu%a3 * 4._rk + liu%b3
    end if

    if (d_z_shift <= d_z_crit) then
        h_cap_pot = h_t_pot
    else
        h_cap_pot = min(liu%a4 * d_z_shift**liu%b4 / 24._rk, h_t_pot)
    end if

    w_root = sum(lyr(:)%k_expl * lyr(:)%h)

    if (w_root >= w_crit) then
        h_cap_rise = 0._rk
    else if (w_root > w_steady) then
        h_cap_rise = h_cap_pot * (w_crit - w_root) / max(1.0e-9_rk, w_crit - w_steady)
    else
        h_cap_rise = h_cap_pot
    end if

end function capillary_rise

subroutine distribute_cap_rise(h_cap_rise, root_z, s_id, hr, lyr)

    real(rk), intent(in) :: h_cap_rise, root_z
    integer, intent(in) :: s_id, hr
    type(soil_layer_status), intent(inout) :: lyr(:)

    integer :: bottom_lyr, i
    real(rk) :: h_sat, h_lyr, h_free, h_remaining, tot_depth

    lyr(:)%h_capil_24(hr) = 0._rk
    if (h_cap_rise <= 0) return

    tot_depth = 0._rk
    h_remaining = h_cap_rise

    bottom_lyr = size(lyr)
    do i = 1, size(lyr)
        tot_depth = tot_depth + soil_db(s_id)%thickness(i)
        if (root_z * 1000._rk <= tot_depth) then
            bottom_lyr = max(i - 1, 1)
            exit
        end if
    end do

    do i = bottom_lyr, 1, -1
        h_sat = soil_db(s_id)%t_sat(i) * soil_db(s_id)%thickness(i)
        h_lyr = lyr(i)%h
        h_free = h_sat - h_lyr
        if (h_remaining <= h_free) then
            lyr(i)%h_capil_24(hr) = h_remaining
            exit
        else
            lyr(i)%h_capil_24(hr) = h_sat - h_lyr
            h_remaining = h_remaining - lyr(i)%h_capil_24(hr)
            if (i == 1) then
                call logw("A cell with soil id"//itop(s_id)//"couldn't accept"//ftop(h_remaining)//"mm of capillary "// &
                         & "rise due to reaching full saturation", hour=hr)
            end if
        end if
    end do

    call ensure_fringe_wetting(s_id, bottom_lyr, hr, lyr)

end subroutine distribute_cap_rise

subroutine ensure_fringe_wetting(s_id, bottom, hr, lyr)

    integer, intent(in) :: s_id, bottom, hr
    type(soil_layer_status), intent(inout) :: lyr(:)

    real(rk) :: t_target, t_lyr, h_capil_target
    integer :: i

    t_target = (lyr(bottom)%h + lyr(bottom)%h_capil_24(hr)) / soil_db(s_id)%thickness(bottom)

    do i = bottom + 1, size(lyr)
        t_lyr = lyr(i)%h / soil_db(s_id)%thickness(i)
        if (t_lyr >= t_target) cycle

        h_capil_target = (t_target - t_lyr) * soil_db(s_id)%thickness(i)
        lyr(i)%h_capil_24(hr) = min(h_capil_target, &
                                  & (soil_db(s_id)%t_sat(i) - t_lyr) * soil_db(s_id)%thickness(i))
    end do

end subroutine ensure_fringe_wetting

end module mod_cap_rise
