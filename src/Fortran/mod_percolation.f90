module mod_percolation
use mod_settings, only: pars
use mod_databases, only: soil_db, liu_capillary_params, van_genuchten_params
use mod_utility, only: rk, ftop, itop, no_value, positive
use mod_logger, only: logi, logw, loge
use mod_soil, only: soil_layer_status, lyr_depth_mm, soil_theta_from_psi, soil_capacity_from_psi, soil_k_from_psi
implicit none
private
public :: build_hydraulic_state_from_psi, build_percolation_fluxes_from_state, solve_richards_picard_step, &
          & capillary_rise, distribute_cap_rise

real(rk), parameter :: psi_iface_blend = 10._rk ! [mm] smooth transition band for interface conductivity around saturation
real(rk), parameter :: psi_cap_sat_blend = 20._rk ! [mm] transition band for the positive-psi numerical storage term

contains

subroutine build_hydraulic_state_from_psi(s_id, psi, thickness, k_sat, z_mid,   &
                                        & h_store, head, k_node, cap_h)

    integer, intent(in) :: s_id
    real(rk), intent(in) :: psi(:), thickness(:), k_sat(:), z_mid(:)
    real(rk), intent(out) :: h_store(:), head(:), k_node(:), cap_h(:)

    integer :: i, nly
    real(rk) :: theta, c_theta, se, c_floor

    nly = size(psi)

    do i = 1, nly

        ! Retention curve:
        !   psi < 0  -> theta from van Genuchten
        !   psi >= 0 -> saturated water content
        theta = soil_theta_from_psi(s_id, i, psi(i))

        ! Hydraulic capacity dtheta/dpsi [1/mm]
        ! For psi >= 0 this is zero in rigid-medium Richards;
        ! a small floor is applied below when building cap_h for numerical robustness.
        c_theta = soil_capacity_from_psi(s_id, i, psi(i))

        ! Convert volumetric water content to layer water storage [mm]
        h_store(i) = theta * thickness(i)

        ! Total hydraulic head at layer midpoint [mm]
        head(i) = z_mid(i) + psi(i)

        ! Unsaturated/saturated hydraulic conductivity [mm/hr]
        k_node(i) = soil_k_from_psi(s_id, i, psi(i), k_sat(i))

        ! Convert dtheta/dpsi [1/mm] to dh/dpsi [mm/mm].
        ! Above saturation, theta is fixed at theta_sat, so this is purely a
        ! numerical pressure-storage term. Keep it much smaller than the
        ! unsaturated floor so positive psi can relax back below zero promptly.
        if (psi(i) >= 0._rk) then
            ! Keep some numerical storage just above saturation, but taper it
            ! from the near-saturated unsaturated floor down to c_psi_sat as
            ! positive pressure grows. This smooths the psi=0 crossing during
            ! drainage events without reintroducing a large hidden pressure
            ! reservoir for strongly pressurized states.
            c_floor = pars%c_psi_sat + (pars%c_psi_min - pars%c_psi_sat) * &
                    & max(0._rk, min(1._rk, 1._rk - psi(i) / positive(psi_cap_sat_blend)))
            cap_h(i) = thickness(i) * c_floor
        else
            se = (theta - soil_db(s_id)%t_res(i)) / positive(soil_db(s_id)%t_sat(i) - soil_db(s_id)%t_res(i))
            se = min(1._rk, max(0._rk, se))

            ! The c_psi_min floor is meant to regularize near-saturated Picard
            ! iterations. If applied uniformly across the whole unsaturated range,
            ! it can dominate the true storage derivative in dry conditions and
            ! make evaporation-driven steps converge very slowly. Taper it off
            ! away from saturation instead of applying it everywhere.
            c_floor = pars%c_psi_min * max(0._rk, min(1._rk, (se - 0.9_rk) / 0.1_rk))
            cap_h(i) = thickness(i) * max(c_theta, c_floor)
        end if

    end do

end subroutine build_hydraulic_state_from_psi

subroutine build_percolation_fluxes_from_state(thickness, z_mid, head, k_node,   &
                                             & h_pond_mean, use_head_bottom, z_wt, &
                                             & q_top, q_out)

    real(rk), intent(in) :: thickness(:), z_mid(:), head(:), k_node(:)
    real(rk), intent(in) :: h_pond_mean, z_wt
    logical, intent(in) :: use_head_bottom
    real(rk), intent(out) :: q_top, q_out(:)

    integer :: i, nly
    real(rk) :: delta_z, dist_top, dist_bot, z_bot_face, k_face, psi_bot, w_press

    nly = size(head)

    ! Top boundary: surface reservoir head if pond exists, else zero-flux.
    if (h_pond_mean > 0._rk) then
        dist_top = 0.5_rk * thickness(1)
        ! The surface reservoir can infiltrate into the soil, but it should not be
        ! recreated by upward seepage from layer 1. When the layer head exceeds the
        ! pond head, treat the top boundary as zero-flux instead of exfiltration.
        q_top = max(0._rk, k_node(1) * (h_pond_mean - head(1)) / positive(dist_top))
    else
        q_top = 0._rk
    end if

    do i = 1, nly-1
        delta_z = abs(z_mid(i) - z_mid(i+1))
        k_face = interface_k(k_node(i), k_node(i+1), 0.5_rk*thickness(i), 0.5_rk*thickness(i+1), &
                           & head(i) - z_mid(i), head(i+1) - z_mid(i+1))
        q_out(i) = k_face * (head(i) - head(i+1)) / positive(delta_z)
    end do

    if (use_head_bottom) then
        dist_bot = abs(z_mid(nly) - z_wt)
        q_out(nly) = k_node(nly) * (head(nly) - z_wt) / positive(dist_bot)
    else
        dist_bot = 0.5_rk * thickness(nly)
        psi_bot = head(nly) - z_mid(nly)
        w_press = sat_transition_weight(psi_bot)

        ! Smoothly blend from free drainage to an atmospheric-head outlet as the
        ! bottom node becomes pressurized, instead of hard-switching at psi = 0.
        q_out(nly) = k_node(nly) + w_press * k_node(nly) * psi_bot / positive(dist_bot)
    end if

end subroutine build_percolation_fluxes_from_state

subroutine solve_richards_picard_step(dt_hr, h0, h_iter, psi_iter, thickness, z_mid, &
                                    & h_res, k_node, cap_h, h_pond_mean, use_head_bottom,   &
                                    & z_wt, h_e_soil, h_t, h_source, psi_new)

    real(rk), intent(in) :: dt_hr
    real(rk), intent(in) :: h0(:), h_iter(:), psi_iter(:), thickness(:), z_mid(:)
    real(rk), intent(in) :: h_res(:), k_node(:), cap_h(:), h_pond_mean, z_wt, h_e_soil
    real(rk), intent(in) :: h_t(:), h_source(:)
    logical, intent(in) :: use_head_bottom
    real(rk), intent(out) :: psi_new(:)

    integer :: i, nly
    logical :: use_pond_top
    real(rk) :: sink_i, demand_i, source_i, extract_i, avail_i
    real(rk) :: delta_z_up, delta_z_dn, dist_top, dist_bot, omega, head_top_iter, w_press
    real(rk) :: k_up, k_dn
    real(rk) :: a(size(h0)), b(size(h0)), c(size(h0)), rhs(size(h0))

    nly = size(h0)

    a(:)   = 0._rk
    b(:)   = 0._rk
    c(:)   = 0._rk
    rhs(:) = 0._rk
    omega  = min(1._rk, max(0.05_rk, pars%psi_relax))

    ! Drying / redistribution without ponding is usually only mildly nonlinear.
    ! In that regime a fixed strong under-relaxation can slow Picard convergence
    ! so much that we exhaust the iteration budget even though the iterates are
    ! moving monotonically toward the solution. Keep damping for ponded or
    ! pressurized states, but allow a full update for fully unpressurized profiles.
    if (h_pond_mean <= 0._rk .and. maxval(psi_iter(:)) <= 0._rk) omega = 1._rk

    if (nly == 1) then
        demand_i = h_t(1) + h_e_soil
        source_i = h_source(1)
        avail_i = max(0._rk, h0(1) - h_res(1)) + max(0._rk, source_i)
        extract_i = min(demand_i, avail_i)
        sink_i = extract_i - source_i

        head_top_iter = z_mid(1) + psi_iter(1)
        use_pond_top = (h_pond_mean > 0._rk .and. h_pond_mean > head_top_iter)

        if (use_pond_top) then
            dist_top = 0.5_rk * thickness(1)
            k_up = k_node(1)

            if (use_head_bottom) then
                dist_bot = abs(z_mid(1) - z_wt)
                k_dn = k_node(1)

                b(1) = cap_h(1) + dt_hr * (k_up/positive(dist_top) + k_dn/positive(dist_bot))
                rhs(1) = h0(1) - h_iter(1) + cap_h(1) * psi_iter(1) - sink_i + &
                         dt_hr * ( (k_up/positive(dist_top)) * (h_pond_mean - z_mid(1)) - &
                                   (k_dn/positive(dist_bot)) * (z_mid(1) - z_wt) )
            else
                b(1) = cap_h(1) + dt_hr * (k_up/positive(dist_top))
                rhs(1) = h0(1) - h_iter(1) + cap_h(1) * psi_iter(1) - sink_i + &
                         dt_hr * ( (k_up/positive(dist_top)) * (h_pond_mean - z_mid(1)) - k_node(1) )
            end if
        else
            if (use_head_bottom) then
                dist_bot = abs(z_mid(1) - z_wt)
                k_dn = k_node(1)

                b(1) = cap_h(1) + dt_hr * (k_dn/positive(dist_bot))
                rhs(1) = h0(1) - h_iter(1) + cap_h(1) * psi_iter(1) - sink_i - &
                         dt_hr * (k_dn/positive(dist_bot)) * (z_mid(1) - z_wt)
            else
                b(1) = cap_h(1)
                rhs(1) = h0(1) - h_iter(1) + cap_h(1) * psi_iter(1) - sink_i - dt_hr * k_node(1)
            end if
        end if

        call solve_tridiagonal(a, b, c, rhs, psi_new)
        psi_new(:) = psi_iter(:) + omega * (psi_new(:) - psi_iter(:))
        return
    end if

    ! top row
    demand_i = h_t(1) + h_e_soil
    source_i = h_source(1)
    avail_i = max(0._rk, h0(1) - h_res(1)) + max(0._rk, source_i)
    extract_i = min(demand_i, avail_i)
    sink_i = extract_i - source_i
    delta_z_dn = abs(z_mid(1) - z_mid(2))
    k_dn = interface_k(k_node(1), k_node(2), 0.5_rk*thickness(1), 0.5_rk*thickness(2), &
                     & psi_iter(1), psi_iter(2))

    head_top_iter = z_mid(1) + psi_iter(1)
    use_pond_top = (h_pond_mean > 0._rk .and. h_pond_mean > head_top_iter)

    if (use_pond_top) then
        dist_top = 0.5_rk * thickness(1)
        k_up = k_node(1)

        b(1) = cap_h(1) + dt_hr * (k_up/positive(dist_top) + k_dn/positive(delta_z_dn))
        c(1) = -dt_hr * (k_dn/positive(delta_z_dn))
        rhs(1) = h0(1) - h_iter(1) + cap_h(1) * psi_iter(1) - sink_i + &
                 dt_hr * ( (k_up/positive(dist_top)) * (h_pond_mean - z_mid(1)) - &
                           (k_dn/positive(delta_z_dn)) * (z_mid(1) - z_mid(2)) )
    else
        b(1) = cap_h(1) + dt_hr * (k_dn/positive(delta_z_dn))
        c(1) = -dt_hr * (k_dn/positive(delta_z_dn))
        rhs(1) = h0(1) - h_iter(1) + cap_h(1) * psi_iter(1) - sink_i - &
                 dt_hr * (k_dn/positive(delta_z_dn)) * (z_mid(1) - z_mid(2))
    end if

    ! interior rows
    do i = 2, nly-1
        demand_i = h_t(i)
        source_i = h_source(i)
        avail_i = max(0._rk, h0(i) - h_res(i)) + max(0._rk, source_i)
        extract_i = min(demand_i, avail_i)
        sink_i = extract_i - source_i

        delta_z_up = abs(z_mid(i-1) - z_mid(i))
        delta_z_dn = abs(z_mid(i)   - z_mid(i+1))

        k_up = interface_k(k_node(i-1), k_node(i),   0.5_rk*thickness(i-1), 0.5_rk*thickness(i), &
                         & psi_iter(i-1), psi_iter(i))
        k_dn = interface_k(k_node(i),   k_node(i+1), 0.5_rk*thickness(i),   0.5_rk*thickness(i+1), &
                         & psi_iter(i), psi_iter(i+1))

        a(i) = -dt_hr * (k_up/positive(delta_z_up))
        b(i) =  cap_h(i) + dt_hr * (k_up/positive(delta_z_up) + k_dn/positive(delta_z_dn))
        c(i) = -dt_hr * (k_dn/positive(delta_z_dn))

        rhs(i) = h0(i) - h_iter(i) + cap_h(i) * psi_iter(i) - sink_i + &
                 dt_hr * ( (k_up/positive(delta_z_up)) * (z_mid(i-1) - z_mid(i)) - &
                           (k_dn/positive(delta_z_dn)) * (z_mid(i)   - z_mid(i+1)) )
    end do

    ! bottom row
    demand_i = h_t(nly)
    source_i = h_source(nly)
    avail_i = max(0._rk, h0(nly) - h_res(nly)) + max(0._rk, source_i)
    extract_i = min(demand_i, avail_i)
    sink_i = extract_i - source_i
    delta_z_up = abs(z_mid(nly-1) - z_mid(nly))
    k_up = interface_k(k_node(nly-1), k_node(nly), 0.5_rk*thickness(nly-1), 0.5_rk*thickness(nly), &
                     & psi_iter(nly-1), psi_iter(nly))

    a(nly) = -dt_hr * (k_up/positive(delta_z_up))

    if (use_head_bottom) then
        dist_bot = abs(z_mid(nly) - z_wt)
        k_dn = k_node(nly)

        b(nly) = cap_h(nly) + dt_hr * (k_up/positive(delta_z_up) + k_dn/positive(dist_bot))
        rhs(nly) = h0(nly) - h_iter(nly) + cap_h(nly) * psi_iter(nly) - sink_i + &
                   dt_hr * ( (k_up/positive(delta_z_up)) * (z_mid(nly-1) - z_mid(nly)) - &
                             (k_dn/positive(dist_bot))   * (z_mid(nly)   - z_wt) )
    else
        dist_bot = 0.5_rk * thickness(nly)
        k_dn = k_node(nly)
        w_press = sat_transition_weight(psi_iter(nly))

        ! Keep the free-drainage gravity term, and smoothly add the extra
        ! pressure-driven outlet conductance as the bottom node approaches and
        ! crosses saturation.
        b(nly) = cap_h(nly) + dt_hr * (k_up/positive(delta_z_up) + w_press * k_dn/positive(dist_bot))
        rhs(nly) = h0(nly) - h_iter(nly) + cap_h(nly) * psi_iter(nly) - sink_i + &
                   dt_hr * ( (k_up/positive(delta_z_up)) * (z_mid(nly-1) - z_mid(nly)) - k_dn )
    end if

    call solve_tridiagonal(a, b, c, rhs, psi_new)
    psi_new(:) = psi_iter(:) + omega * (psi_new(:) - psi_iter(:))

end subroutine solve_richards_picard_step

pure real(rk) function harmonic_k(k1, k2, d1, d2)
    real(rk), intent(in) :: k1, k2, d1, d2
    harmonic_k = (d1 + d2) / ( d1 / positive(k1) + d2 / positive(k2) )
end function harmonic_k

pure real(rk) function geometric_k(k1, k2)
    real(rk), intent(in) :: k1, k2
    geometric_k = sqrt(max(0._rk, k1) * max(0._rk, k2))
end function geometric_k

pure real(rk) function sat_transition_weight(psi)
    real(rk), intent(in) :: psi

    sat_transition_weight = min(1._rk, max(0._rk, 0.5_rk * (1._rk + psi / positive(psi_iface_blend))))
end function sat_transition_weight

pure real(rk) function interface_k(k1, k2, d1, d2, psi1, psi2)
    real(rk), intent(in) :: k1, k2, d1, d2, psi1, psi2
    real(rk) :: w_sat

    ! A hard switch at psi = 0 can make face conductivities jump from one
    ! iterate to the next when layers hover around saturation. Blend the
    ! saturated layered-flow harmonic mean with the unsaturated geometric mean
    ! smoothly across a narrow band around zero pressure head.
    w_sat = sat_transition_weight(psi1) * sat_transition_weight(psi2)
    interface_k = w_sat * harmonic_k(k1, k2, d1, d2) + (1._rk - w_sat) * geometric_k(k1, k2)
end function interface_k

subroutine solve_tridiagonal(a, b, c, rhs, x)
    real(rk), intent(in)  :: a(:), b(:), c(:), rhs(:)
    real(rk), intent(out) :: x(:)

    integer :: i, n
    real(rk) :: cp(size(rhs)), dp(size(rhs)), denom

    n = size(rhs)

    cp(1) = c(1) / positive(b(1))
    dp(1) = rhs(1) / positive(b(1))

    do i = 2, n
        denom = b(i) - a(i) * cp(i-1)
        cp(i) = merge(c(i) / positive(denom), 0._rk, i < n)
        dp(i) = (rhs(i) - a(i) * dp(i-1)) / positive(denom)
    end do

    x(n) = dp(n)
    do i = n-1, 1, -1
        x(i) = dp(i) - cp(i) * x(i+1)
    end do
end subroutine solve_tridiagonal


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
    type(liu_capillary_params), intent(in) :: liu ! a3-4 and b1-4 parameters from Liu's paper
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
    w_root = sum(lyr(:)%k_expl * lyr(:)%h)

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

    bottom_lyr = size(lyr)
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
        h_lyr = lyr(i)%h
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

    t_target = (lyr(bottom)%h + lyr(bottom)%h_capil_24(hr)) / soil_db(s_id)%thickness(bottom)

    do i = bottom + 1, size(lyr)
        t_lyr = lyr(i)%h / soil_db(s_id)%thickness(i)
        if (t_lyr >= t_target) cycle
        h_capil_target = (t_target - t_lyr) * soil_db(s_id)%thickness(i) ! Tries to reach the same theta as the rootzone's bottom layer...
        lyr(i)%h_capil_24(hr) = min(h_capil_target, (soil_db(s_id)%t_sat(i) - t_lyr) * soil_db(s_id)%thickness(i)) ! But is capped by saturation
    end do
end subroutine ensure_fringe_wetting

end module mod_percolation
