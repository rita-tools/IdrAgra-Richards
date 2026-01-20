module mod_percolation
use mod_databases, only: soil_db
use mod_utility, only: rk
use mod_logger, only: logi, logw, loge
use mod_soil, only: soil_layer_status
implicit none
private
public :: percolate

contains

! Brooks & Corey, 1966 - Properties of porous media affecting fluid flow
function percolate(h_lyr, id, ly) result(h_perc)
    real(rk), intent(in) :: h_lyr
    integer, intent(in) :: id, ly

    real(rk) :: h_perc, t_lyr, thickness, t_sat, t_res, k_sat, n_brooks

    thickness = soil_db(id)%thickness(ly)
    t_sat = soil_db(id)%t_sat(ly)
    t_res = soil_db(id)%t_res(ly)
    k_sat = soil_db(id)%k_sat(ly)
    n_brooks = soil_db(id)%n_brooks(ly)

    t_lyr = h_lyr / thickness

    if (t_lyr <= t_res) then
        h_perc = 0.0
    else if (t_lyr >= t_sat) then
        h_perc = k_sat
    else
        h_perc = k_sat * ((t_lyr - t_res) / (t_sat - t_res))**n_brooks ! Note that using all h_ instead of all t_ would be mathematically equivalent
    end if
end function percolate

! Capillary rise model reference:
!   Liu, Pereira, Fernando, 2006
!   Fluxes through the bottom boundary of the root zone in silty soils: Parametric approaches to estimate groundwater contribution and percolation
!   Agricultural water management 84(2006):27-40
function capillary_rise(root_z, wtable_z, h_et_pot, lyr, pp, cell, s_id, date) result(h_cap_rise)
    real(rk), intent(in) :: root_z, wtable_z ! root and water table depths from soil surface (positive, m)
    real(rk), intent(in) :: h_et_pot         ! potential evapotranspiration (mm/hour)
    integer, intent(in) :: cell, s_id
    character(len=10), intent(in) :: date
    type(percolation_params), intent(in) :: pp
    type(soil_layer_status), intent(in) :: lyr(:)
    real(rk) :: h_cap_rise, h_cap_pot
    real(rk) :: delta_z, d_z_shift, d_z_crit
    real(rk) :: w_fc_root, w_wp_root, a2, w_crit, w_steady ! water storage variables (mm)

    delta_z = wtable_z - root_z
    d_z_shift = delta_z + 1._rk ! Shift for consistency with Liu et al., in which root length is fixed at 1 m and groundwater depth is relative to the surface.
                                ! Here, we allow variable root depths and consider groundwater depth relative to root depth
                                ! (but offsetted by 1, so that when zroot = 1 m the equations are equivalent to Liu et al., because then dz_shift = wtable_z).

    if (delta_z < 0) then
        call logw("water table seems to be above the root zone depth. This is incompatible with the capillary rise model. "//&
                 &" ensure that the root can't extend into the acquifer.", date, cell)
        h_cap_rise = 0._rk
        return
    end if

    ! Calculates the a1 and a2 parameters
    w_fc_root = sum(lyr(:)%k_expl * soil_db(s_id)%t_fc(:) * soil_db(s_id)%thickness(:)) ! a1
    w_wp_root = sum(lyr(:)%k_expl * soil_db(s_id)%t_wp(:) * soil_db(s_id)%thickness(:))
    a2 = 1.1_rk * (w_fc_root + w_wp_root) / 2._rk

    ! Liu et al. Eq. 4
    w_crit = w_fc_root * d_z_shift**pp%b1

    ! Liu et al. Eq. 5
    w_steady = a2 * d_z_shift**pp%b2

    ! Liu et al. Eq. 6 ! The v2 equation here had + (-1 + root_z) on the right-hand side.
                       ! todo: verify whether that was correct or not (this version seems more consistent with the original paper?)
    if (h_et_pot <= 4._rk / 24._rk) then
        d_z_crit = pp%a3 * h_et_pot * 24._rk + pp%b3
    else
        d_z_crit = pp%a3 * 4._rk + pp%b3
    end if

    ! Liu et al. Eq. 7
    h_cap_pot = min((pp%a4 * d_z_shift**pp%b4) / 24._rk, h_et_pot)

    if (d_z_shift <= d_z_crit) then
        h_cap_pot = h_et_pot
    end if

    ! Liu et al. Eq. 9
    w_soil = sum(lyr(:)%k_expl * lyr(:)%h_)
    if (w_soil < w_steady) then
        h_cap_rise = h_cap_pot
    else if (w_soil < w_crit) then
        h_cap_rise = h_cap_pot * (w_crit - w_soil) / max(1.0e-9_rk, w_crit - w_steady)
    else
        h_cap_rise = 0._rk
    end if

end function capillary_rise

! OLD FUNCTION from IdrAgra v2, reported for reference
function cap_rise(sr, depth_under_rz, theta_act, theta_fc, theta_wp, &
                 & transp_pot, eva_pot, a3, a4, b1, b2, b3, b4)

    real(rk),intent(in)::sr                 ! root zone depth (Sr) [m]
    real(rk),intent(in)::depth_under_rz      ! water table under root zone depth [m]
    !
    ! Theta values in this function are dimensionless
    real(rk),intent(in)::theta_act           ! actual water content [-]
    real(rk),intent(in)::theta_fc            ! water content at field capacity [-]
    real(rk),intent(in)::theta_wp            ! water content at wilting point [-]
    !
    real(rk),intent(in)::transp_pot          ! potential transpiration [mm/h]
    real(rk),intent(in)::eva_pot            ! potential evaporation [mm/h]
    !
    real(rk),intent(in)::a3                 ! a3 value (Tables 5 & 7) [-]
    real(rk),intent(in)::a4                 ! a4 value (Tables 5 & 7) [-]
    real(rk),intent(in)::b1                 ! b1 value (Tables 5 & 7) [-]
    real(rk),intent(in)::b2                 ! b2 value (Tables 5 & 7) [-]
    real(rk),intent(in)::b3                 ! b3 value (Tables 5 & 7) [-]
    real(rk),intent(in)::b4                 ! b4 value (Tables 5 & 7) [-]
    !
    real(rk)::cap_rise                      ! capillary rise (output) [mm/h]
    !
    real(rk)::theta_wc                       ! critical soil water storage [-]
    real(rk)::theta_ss                       ! steady soil water storage [-]
    !
    real(rk)::dwc                           ! critical groundwater depth [m]
    real(rk)::h_cap_pot                     ! potential capillary flux [mm/h]

    ! Soil water storage
    theta_wc = theta_fc*(1.+depth_under_rz)**b1                         ! Eq. 4
    theta_ss = 1.1*(theta_fc+theta_wp)/2. * (1+depth_under_rz)**b2      ! Eq. 5

    ! Critical groundwater depth (Eq. 6)
    if(transp_pot+eva_pot<=4./24.)then                               ! (if ET <= 4 mm d-1)
        dwc = a3*(transp_pot+eva_pot)*24.+b3+(-1.+sr) !EAC: adjust dwc if sr < 1
    else
        dwc =(a3*4.+b3) +(-1.+sr) ! EAC: in original paper is 1.4 but it is a general form
    end if

    ! Potential capillary flux (Eq. 7)
    h_cap_pot = (a4*(1+depth_under_rz)**b4)/24.
    h_cap_pot = min(transp_pot, h_cap_pot) ! TODO: check
    ! if(1+depth_under_rz <= dwc)  gmax = max(transp_pot,gmax)
    if (1 + depth_under_rz <= dwc)  h_cap_pot = transp_pot

    cap_rise = h_cap_pot

    ! Capillary rise (Eq. 9)
    if(theta_act < theta_ss)then
        cap_rise = h_cap_pot
    else if(theta_act < theta_wc) then
        cap_rise = h_cap_pot*(theta_wc-theta_act)/(theta_wc-theta_ss)
    else
        cap_rise = 0.
    end if
end function cap_rise

end module mod_percolation