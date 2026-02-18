module mod_percolation
use mod_databases, only: soil_db, capillary_params_liu
use mod_utility, only: rk, ftop, itop, no_value
use mod_logger, only: logi, logw, loge
use mod_soil, only: soil_layer_status, lyr_depth_mm
implicit none
private
public :: percolate, capillary_rise, distribute_cap_rise, set_darcy_fluxes

contains

! Brooks & Corey, 1966 - Properties of porous media affecting fluid flow
subroutine percolate(h_lyr, id, ly, wtable_z, h_perc)
    real(rk), intent(in) :: h_lyr, wtable_z
    integer, intent(in) :: id, ly
    real(rk), intent(out) :: h_perc

    real(rk) :: t_lyr, thickness, t_sat, t_res, k_sat, n_brooks

    thickness = soil_db(id)%thickness(ly)
    t_sat = soil_db(id)%t_sat(ly)
    t_res = soil_db(id)%t_res(ly)
    k_sat = soil_db(id)%k_sat(ly)
    n_brooks = soil_db(id)%n_brooks(ly)

    t_lyr = h_lyr / thickness

    ! At residual humidity, there is no percolation
    if (t_lyr <= t_res) then
        h_perc = 0.0
        return

    ! At saturation, percolation equals k_sat*
    ! (*or: depends on darcy's law, if the layer was already saturated at the beginning of the hour)
    else if (t_lyr >= t_sat) then
        h_perc = k_sat

    ! At intermediate moisture, the h_perc = k, where k is a function of k_sat and soil water content
    else
        h_perc = k_sat * ((t_lyr - t_res) / (t_sat - t_res))**n_brooks ! Note that using all h_ instead of all t_ would be mathematically equivalent

    end if

    ! a non-saturated layer partially covered by the water table can be thought of as 2 sublayers, with the bottom one being entirely under the water table;
    ! if we applied darcy's law to that sublayer we would get z_top=p_bot --> q=0 --> no percolation
    if (wtable_z*1000._rk <= lyr_depth_mm(id, ly, "bottom")) h_perc = 0._rk 

end subroutine percolate

subroutine set_darcy_fluxes(h_pond, wtable_z, s_id, is_saturated, darcy_q)
    real(rk), intent(in) :: h_pond, wtable_z
    integer, intent(in) :: s_id
    logical, intent(in) :: is_saturated(:)
    real(rk), intent(out) :: darcy_q(:)

    integer :: ly, bot, n_lyrs

    darcy_q(:) = no_value
    n_lyrs = size(is_saturated)
    ly = 1
    do while (ly <= n_lyrs)
        if (.not. is_saturated(ly)) then
            ly = ly + 1
            cycle
        end if

        ! ly is the top of a saturated block; find bottom (equals top if only one layer is saturated)
        bot = ly
        do
            if (bot >= n_lyrs) exit
            if (.not. is_saturated(bot+1)) exit
            bot = bot + 1
        end do

        ! compute flux for this block
        darcy_q(ly:bot) = darcy_law(h_pond, wtable_z, s_id, ly, bot)

        ly = bot + 1
    end do
end subroutine

! Calculates the flux (q) through one or more saturated layers
function darcy_law(h_pond, wtable_z, id, top_ly, bot_ly) result(darcy_q)
    real(rk), intent(in) :: h_pond, wtable_z
    integer, intent(in)  :: id, top_ly, bot_ly
    real(rk) :: darcy_q

    real(rk) :: z_top, z_bot       ! Elevation of the block boundaries (mm) (with z=0 at bottom boundary)
    real(rk) :: p_top, p_bot       ! Pressure heads at the block boundaries (mm)
    real(rk) :: d_top, d_bot, d_wt ! Depth from surface (mm)

    real(rk) :: d_bot_eff          ! Effective bottom depth for Darcy (mm): WT if within block, else d_bot
    real(rk) :: resistance         ! Sum(thickness/k) from top_ly down to effective bottom (d_bot_eff)

    integer  :: ly
    real(rk) :: ly_top, ly_bot
    real(rk) :: thick_part

    ! debug stop
    if (top_ly == 1 .and. bot_ly == 5) then
        call logi("Calculating darcy's flux for the entire profile")
    end if

    d_wt  = wtable_z * 1000._rk                 ! depth from surface to WT (mm)
    d_top = lyr_depth_mm(id, top_ly, "top")     ! depth from surface (mm)
    d_bot = lyr_depth_mm(id, bot_ly, "bottom")  ! depth from surface (mm)

    ! If WT is within the saturated block, use it as bottom boundary (p=0 at WT)
    if (d_wt > d_top .and. d_wt < d_bot) then
        d_bot_eff = d_wt
    else
        d_bot_eff = d_bot
    end if

    z_bot = 0._rk                 ! Reference elevation (now at d_bot_eff)
    z_top = d_bot_eff - d_top     ! elevation == effective block thickness (mm)

    if (top_ly == 1) then
        p_top = h_pond                          ! pond pressure at surface (mm)
    else
        p_top = max(d_top - d_wt, 0._rk)        ! WT-derived pressure (mm)
    end if

    if (d_bot_eff == d_wt) then
        p_bot = 0._rk                           ! at WT: pressure head is 0 by definition
    else
        p_bot = max(d_bot - d_wt, 0._rk)        ! WT-derived pressure at bottom (mm)
    end if

    ! Compute hydraulic resistance only down to the effective bottom boundary
    resistance = 0._rk
    do ly = top_ly, bot_ly
        ly_top = lyr_depth_mm(id, ly, "top")
        ly_bot = lyr_depth_mm(id, ly, "bottom")

        if (d_bot_eff >= ly_bot) then
            ! Whole layer contributes
            resistance = resistance + soil_db(id)%thickness(ly) / soil_db(id)%k_sat(ly)
        else if (d_bot_eff > ly_top) then
            ! WT (or effective bottom) is inside this layer: only partial thickness contributes
            thick_part = d_bot_eff - ly_top
            resistance = resistance + thick_part / soil_db(id)%k_sat(ly)
            exit
        else
            ! Effective bottom is above this layer top => no contribution and we're done
            exit
        end if
    end do

    darcy_q = ((z_top + p_top) - (z_bot + p_bot)) / resistance
end function darcy_law

! Capillary rise model reference:
!   Liu, Pereira, Fernando, 2006
!   Fluxes through the bottom boundary of the root zone in silty soils: Parametric approaches to estimate groundwater contribution and percolation
!   Agricultural water management 84(2006):27-40
! todo: for bare soil, use 1m and consider evaporation only (also in place of transpiration eq 7)
function capillary_rise(root_z, wtable_z, h_et0, h_t_pot, lyr, liu, cell, s_id, date, hr) result(h_cap_rise)
    real(rk), intent(in) :: root_z, wtable_z ! root and water table depths from soil surface (positive, m)
    real(rk), intent(in) :: h_et0, h_t_pot ! ET0 and potential transpiration (mm/hour)
    integer, intent(in) :: cell, s_id, hr
    character(len=10), intent(in) :: date
    type(capillary_params_liu), intent(in) :: liu ! a3-4 and b1-4 parameters from Liu's paper
    type(soil_layer_status), intent(in) :: lyr(:)
    real(rk) :: h_cap_rise, h_cap_pot
    real(rk) :: delta_z, d_z_shift, d_z_crit
    real(rk) :: w_fc_root, w_wp_root, a2, w_crit, w_steady, w_root ! water storage variables (mm)

    delta_z = wtable_z - root_z
    if (delta_z < 0) then
        call logw("water table seems to be above the root zone depth. This is incompatible with the capillary rise model. "//&
                 &" ensure that the root can't extend into the acquifer.", date, cell, hour=hr)
        h_cap_rise = 0._rk
        return
    end if

    ! Distance between water table and root, + 1 m shift
    d_z_shift = delta_z + 1._rk ! Shift for consistency with Liu et al., in which root length is fixed at 1 m and groundwater depth is relative to the surface.
                                ! Here, we allow variable root depths and consider groundwater depth relative to root depth
                                ! (but offset by 1, so that when root_z = 1 m the equations become equivalent to Liu et al., because then dz_shift = wtable_z = Dw [in the paper]).

    ! Calculates the a1 and a2 parameters
    w_fc_root = sum(lyr(:)%k_expl * soil_db(s_id)%t_fc(:) * soil_db(s_id)%thickness(:)) ! a1
    w_wp_root = sum(lyr(:)%k_expl * soil_db(s_id)%t_wp(:) * soil_db(s_id)%thickness(:))
    a2 = 1.1_rk * (w_fc_root + w_wp_root) / 2._rk

    ! Liu et al. Eq. 4
    ! Critical water storage: water storage below which upward fluxes initiate.
    ! In reality, this also depends on ET demand, but it's only noticeable when d_z_shift is high -
    ! - and in that case, the upward fluxes are very small anyway.
    w_crit = w_fc_root * d_z_shift**liu%b1

    ! Liu et al. Eq. 5
    w_steady = a2 * d_z_shift**liu%b2

    ! Liu et al. Eq. 6 ! The v2 equation here had + (-1 + root_z) on the right-hand side. This version is more consistent with Liu.
    ! Distance between water table and root zone below which capillary rise can fully meet ET demand (h_cap_pot = h_et_pot)
    if (h_et0 <= 4._rk / 24._rk) then
        d_z_crit = liu%a3 * h_et0 * 24._rk + liu%b3
    else
        d_z_crit = liu%a3 * 4._rk + liu%b3
    end if

    ! Liu et al. Eq. 7
    ! Maximum capillary rise, depends on water table depth but is limited by transpiration demand
    if (d_z_shift <= d_z_crit) then ! Note: This might look like we are comparing a shifted depth with a non-shifted depth. But the key here is that the left term was shifted to make sure it's consistent with Liu's formulation, and the right term was obtained as a function of ET only - so it's necessarily consistent as well.
        h_cap_pot = h_t_pot
    else
        h_cap_pot = min(liu%a4 * d_z_shift**liu%b4 / 24._rk, h_t_pot)
    end if

    ! Liu et al. Eq. 9
    w_root = sum(lyr(:)%k_expl * lyr(:)%h_)

    if (w_root >= w_crit) then
        h_cap_rise = 0._rk ! soil too wet to trigger rise
    else if (w_root > w_steady) then
        h_cap_rise = h_cap_pot * (w_crit - w_root) / max(1.0e-9_rk, w_crit - w_steady)
    else
        h_cap_rise = h_cap_pot ! soil very dry, pulls a lot from groundwater
    end if

end function capillary_rise

! Distributes h_cap_rise into the rootzone layers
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

    do i = 1, size(lyr)
        tot_depth = tot_depth + soil_db(s_id)%thickness(i)
        if (root_z*1000._rk <= tot_depth) then
            bottom_lyr = max(i - 1, 1)
            exit
        end if
    end do

    ! Temporarily fills the bottom layer up to saturation, then redistributes the excess to upper layers
    ! Todo: consider implementing a distribution equation based on thickness and depth of each layer
    do i = bottom_lyr, 1, -1 ! goes from bottom layer to layer 1 going backwards (-1)
        h_sat = soil_db(s_id)%t_sat(i) * soil_db(s_id)%thickness(i)
        h_lyr = lyr(i)%h_
        h_free = h_sat - h_lyr
        if (h_remaining <= h_free) then
            lyr(i)%h_capil_24(hr) = h_remaining
            exit
        else
            lyr(i)%h_capil_24(hr) = h_sat - h_lyr
            h_remaining = h_remaining - lyr(i)%h_capil_24(hr)
            if (i == 1) call logw("A cell with soil id"//itop(s_id)//"couldn't accept"//ftop(h_remaining)//"mm of capillary "// &
                                & "rise due to reaching full saturation", hour=hr)
        end if
    end do

    call ensure_fringe_wetting (s_id, bottom_lyr, hr, lyr(:))
end subroutine distribute_cap_rise

! Gives extra water to layers below the rootzone if they are drier than the rootzone's bottom layer
! Todo: consider implemnting a distribution which follows a curve bringing layers closer to the water table closer to saturation
subroutine ensure_fringe_wetting(s_id, bottom, hr, lyr)
    integer, intent(in) :: s_id, bottom, hr
    type(soil_layer_status), intent(inout) :: lyr(:)
    real(rk) :: t_target, t_lyr, h_capil_target
    integer :: i

    t_target = (lyr(bottom)%h_ + lyr(bottom)%h_capil_24(hr)) / soil_db(s_id)%thickness(bottom)

    do i = bottom + 1, size(lyr)
        t_lyr = lyr(i)%h_ / soil_db(s_id)%thickness(i)
        if (t_lyr >= t_target) cycle
        h_capil_target = (t_target - t_lyr) * soil_db(s_id)%thickness(i) ! Tries to reach the same theta as the rootzone's bottom layer...
        lyr(i)%h_capil_24(hr) = min(h_capil_target, (soil_db(s_id)%t_sat(i) - t_lyr) * soil_db(s_id)%thickness(i)) ! But is capped by saturation
    end do
end subroutine ensure_fringe_wetting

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