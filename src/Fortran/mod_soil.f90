module mod_soil
    use mod_utility, only: rk, positive
    use mod_databases, only: soil_db, vg_smoothing_cache
    use mod_settings, only: pars
    implicit none
    private
    public :: soil_layer_status, soil_status, initialize_layer_state_from_theta, initialize_pressure_head, soil_psi_from_se, &
            & sat_dt_dpsi, get_vg_state

    ! Near-saturation numerical retention smoothing. This splice is used for
    ! theta(psi) and dtheta/dpsi only; hydraulic conductivity stays on the
    ! standard Mualem-van Genuchten curve. Internal pressure-head units here are mm.

type soil_layer_status
    real(rk) :: h                        ! current water content in the layer (mm)
    real(rk) :: psi                      ! current pressure head in the layer (mm)
    real(rk) :: k_expl                   ! fraction of the layer's thickness that is explored by roots
    real(rk) :: et_frac                  ! fraction of the total ET0 for the day that should be extracted from this layer
    real(rk), dimension(24) :: h_t_24 = 0._rk    ! transpiration out of the layer in the last 24 hours ! todo: eventually move all fluxes (h_t, h_e, h_inf, h_perc, h_runoff) somewhere else
    real(rk), dimension(24) :: h_perc_24 = 0._rk ! percolation out of the layer in the last 24 hours
    real(rk), dimension(24) :: h_preferential_flow_received_24 = 0._rk ! preferential flow deposited into the layer in the last 24 hours
end type
type soil_status
    real(rk) :: h_pond = 0._rk          ! ponding height (mm)
    real(rk) :: fw = 1._rk              ! fraction of soil surface that is wet
    real(rk) :: fe = 1._rk              ! fraction of soil surface that is exposed
    real(rk) :: t_rootzone              ! average volumetric water content (theta) of the profile, weighted by et_frac
    real(rk) :: h_intercept             ! canopy interception in the current day
    real(rk) :: h_de = 0._rk            ! cumulative soil evaporation depletion since the last surface wetting event (FAO56 De)
    real(rk), dimension(24) :: h_e_24 = 0._rk   ! evaporation in the last 24 hours
    real(rk), dimension(24) :: h_inf_24 = 0._rk ! infiltration in the last 24 hours
    real(rk), dimension(24) :: h_preferential_flow_bottom_24 = 0._rk ! preferential flow routed below the profile in the last 24 hours
    real(rk) :: h_runoff                ! Runoff in the current day
    type(soil_layer_status), allocatable :: lyr (:)
end type

contains

! Initializes layer water storage and pressure head from volumetric water content.
! This keeps the stored h and the primary psi state consistent from the first timestep.
subroutine initialize_layer_state_from_theta(s_id, t_in, thickness, h_store, psi)
    integer, intent(in) :: s_id
    real(rk), intent(in) :: t_in(:), thickness(:)
    real(rk), intent(out) :: h_store(:), psi(:)

    integer :: i, nly
    real(rk) :: theta

    nly = size(t_in)

    do i = 1, nly
        theta = min(soil_db(s_id)%t_sat(i), max(soil_db(s_id)%t_res(i), t_in(i)))
        h_store(i) = theta * thickness(i)
    end do

    call initialize_pressure_head(s_id, h_store, thickness, psi)
end subroutine initialize_layer_state_from_theta

! Used to initialize the pressure head profile from the initial water content profile.
! During the simulation, the opposite is true: pressure head is the primary variable and water content is derived from it.
subroutine initialize_pressure_head(s_id, h, thickness, psi)
    integer, intent(in) :: s_id
    real(rk), intent(in) :: h(:), thickness(:)
    real(rk), intent(out) :: psi(:)

    integer :: ly, nly
    real(rk) :: t, se

    nly = size(h)

    do ly = 1, nly
        t = h(ly) / thickness(ly)

        ! Keep theta within admissible bounds before inverting retention
        t = min(soil_db(s_id)%t_sat(ly), max(soil_db(s_id)%t_res(ly), t))

        if (t >= soil_db(s_id)%t_sat(ly) - pars%h_converg / positive(thickness(ly))) then
            ! Saturated (or numerically indistinguishable from saturated):
            ! initialize at zero pressure head
            psi(ly) = 0._rk
        else
            se = (t - soil_db(s_id)%t_res(ly)) / &
                 positive(soil_db(s_id)%t_sat(ly) - soil_db(s_id)%t_res(ly))

            se = min(1._rk, max(tiny(1._rk), se))
            psi(ly) = soil_psi_from_se(s_id, ly, se)
        end if
    end do

end subroutine initialize_pressure_head

! ---------------- van Genuchten retention wrappers ----------------
! These use the standard van Genuchten relation except for the tiny near-saturation
! smoothing band configured by pars%psi_sat_smoothing_mm.

pure real(rk) function get_saturation_smoothing_start()
    if (pars%psi_sat_smoothing_mm > 0._rk) then
        get_saturation_smoothing_start = -pars%psi_sat_smoothing_mm
    else
        get_saturation_smoothing_start = 0._rk
    end if
end function get_saturation_smoothing_start

pure real(rk) function vg_psi_from_se(se, alpha, n, m)
    real(rk), intent(in) :: se, alpha, n, m
    real(rk) :: se_b

    se_b = min(1._rk, max(tiny(1._rk), se))

    if (se_b >= 1._rk) then
        vg_psi_from_se = 0._rk
    else
        vg_psi_from_se = - ( (se_b**(-1._rk/m) - 1._rk)**(1._rk/n) ) / alpha
    end if
end function vg_psi_from_se

! Cubic Hermite interpolation uses a single cubic polynomial that matches both the value and the slope at the two endpoints.
! Here it smooths the saturation transition so theta(psi) and dtheta/dpsi stay continuous.
pure subroutine cubic_hermite_value_and_slope(x, x1, x2, y1, dy1, y2, dy2, y, dy)
    real(rk), intent(in) :: x, x1, x2, y1, dy1, y2, dy2
    real(rk), intent(out) :: y, dy
    real(rk) :: dx, t
    real(rk) :: h00, h10, h01, h11
    real(rk) :: dh00, dh10, dh01, dh11

    dx = positive(x2 - x1)
    t = min(1._rk, max(0._rk, (x - x1) / dx))

    h00 =  2._rk*t**3 - 3._rk*t**2 + 1._rk
    h10 =        t**3 - 2._rk*t**2 + t
    h01 = -2._rk*t**3 + 3._rk*t**2
    h11 =        t**3 -       t**2

    dh00 =  6._rk*t**2 - 6._rk*t
    dh10 =  3._rk*t**2 - 4._rk*t + 1._rk
    dh01 = -6._rk*t**2 + 6._rk*t
    dh11 =  3._rk*t**2 - 2._rk*t

    y = h00 * y1 + h10 * dx * dy1 + h01 * y2 + h11 * dx * dy2
    dy = (dh00 * y1 + dh10 * dx * dy1 + dh01 * y2 + dh11 * dx * dy2) / dx
end subroutine cubic_hermite_value_and_slope

pure subroutine get_vg_theta_and_capacity(psi, alpha, n, m, t_res, t_sat, rc, theta, dt_dpsi)
    real(rk), intent(in) :: psi, alpha, n, m, t_res, t_sat
    type(vg_smoothing_cache), intent(in) :: rc
    real(rk), intent(out) :: theta, dt_dpsi
    real(rk) :: psi_smooth_start, x, x_pow_n, x_pow_nm1, inv_term, se

    psi_smooth_start = get_saturation_smoothing_start()

    if (psi >= 0._rk) then
        theta = t_sat
        dt_dpsi = 0._rk
    else if (psi_smooth_start < 0._rk .and. psi > psi_smooth_start) then
        ! If we are very close to saturation (psi is between 0 and -pars%psi_sat_smoothing_mm), the shape of the vg curve is smoothed.
        call cubic_hermite_value_and_slope(psi, psi_smooth_start, 0._rk, rc%t_smooth_start,     &
                                         & rc%dt_dpsi_smooth_start, t_sat, 0._rk, theta, dt_dpsi)
    else
        x = alpha * abs(psi)
        x_pow_n = x**n
        if (x > 0._rk) then
            x_pow_nm1 = x_pow_n / x
        else
            x_pow_nm1 = 0._rk
        end if
        inv_term = 1._rk + x_pow_n
        se = inv_term**(-m)

        theta = t_res + se * (t_sat - t_res)

        ! Se = (1 + (alpha*|psi|)^n)^(-m). For psi < 0, d|psi|/dpsi = -1,
        ! hence dSe/dpsi is positive.
        dt_dpsi = (t_sat - t_res) * m * n * alpha * x_pow_nm1 * inv_term**(-m-1._rk)
    end if
end subroutine get_vg_theta_and_capacity

pure real(rk) function vg_psi_from_theta(theta, alpha, n, m, t_res, t_sat, rc)
    real(rk), intent(in) :: theta, alpha, n, m, t_res, t_sat
    type(vg_smoothing_cache), intent(in) :: rc
    real(rk) :: t_target, t_mid, dt_dpsi_mid
    real(rk) :: se_mod, psi_smooth_start, psi_lo, psi_hi, psi_mid
    integer :: iter

    psi_smooth_start = get_saturation_smoothing_start()

    t_target = min(t_sat, max(t_res, theta))

    if (t_target >= t_sat) then
        vg_psi_from_theta = 0._rk
        return
    end if

    if (psi_smooth_start >= 0._rk) then
        se_mod = (t_target - t_res) / positive(t_sat - t_res)
        se_mod = min(1._rk, max(tiny(1._rk), se_mod))
        vg_psi_from_theta = vg_psi_from_se(se_mod, alpha, n, m)
        return
    end if

    if (t_target >= rc%t_smooth_start) then
        psi_lo = psi_smooth_start
        psi_hi = 0._rk

        do iter = 1, 40
            psi_mid = 0.5_rk * (psi_lo + psi_hi)
            call get_vg_theta_and_capacity(psi_mid, alpha, n, m, t_res, t_sat, rc, t_mid, dt_dpsi_mid)
            if (t_mid < t_target) then
                psi_lo = psi_mid
            else
                psi_hi = psi_mid
            end if
        end do

        vg_psi_from_theta = 0.5_rk * (psi_lo + psi_hi)
    else
        se_mod = (t_target - t_res) / positive(t_sat - t_res)
        se_mod = min(1._rk, max(tiny(1._rk), se_mod))
        vg_psi_from_theta = vg_psi_from_se(se_mod, alpha, n, m)
    end if
end function vg_psi_from_theta

pure subroutine get_vg_state(s_id, lyr_n, psi, theta, kr, dt_dpsi)
    integer, intent(in) :: s_id, lyr_n
    real(rk), intent(in) :: psi
    real(rk), intent(out) :: theta, kr
    real(rk), intent(out), optional :: dt_dpsi

    real(rk) :: alpha, n, m, l, t_res, t_sat, dt_dpsi_local
    real(rk) :: psi_smooth_start, x, x_pow_n, x_pow_nm1, inv_term, se, f_se
    type(vg_smoothing_cache) :: rc

    t_sat = soil_db(s_id)%t_sat(lyr_n)

    ! Saturated fast path: we know the state exactly and can skip all the van Genuchten calculations.
    if (psi >= 0._rk) then
        theta = t_sat
        kr = 1._rk
        if (present(dt_dpsi)) dt_dpsi = 0._rk
        return
    end if

    alpha = soil_db(s_id)%vg(lyr_n)%a
    n = soil_db(s_id)%vg(lyr_n)%n
    m = soil_db(s_id)%vg(lyr_n)%m
    l = pars%mualem_l
    t_res = soil_db(s_id)%t_res(lyr_n)
    rc = soil_db(s_id)%vg_smooth(lyr_n)
    psi_smooth_start = get_saturation_smoothing_start()

    x = alpha * abs(psi)
    x_pow_n = x**n
    inv_term = 1._rk + x_pow_n
    se = inv_term**(-m)

    if (psi_smooth_start < 0._rk .and. psi > psi_smooth_start) then
        ! Retention/capacity use the tiny near-saturation smoothing splice.
        call cubic_hermite_value_and_slope(psi, psi_smooth_start, 0._rk, rc%t_smooth_start,           &
                                         & rc%dt_dpsi_smooth_start, t_sat, 0._rk, theta, dt_dpsi_local)
    else
        theta = t_res + se * (t_sat - t_res)

        if (present(dt_dpsi)) then
            x_pow_nm1 = x_pow_n / x
            dt_dpsi_local = (t_sat - t_res) * m * n * alpha * x_pow_nm1 * inv_term**(-m-1._rk)
        end if
    end if

    ! Conductivity stays on the plain Mualem-van Genuchten curve.
    f_se = 1._rk - (x_pow_n / inv_term)**m
    kr = se**l * f_se**2

    if (present(dt_dpsi)) dt_dpsi = dt_dpsi_local
end subroutine get_vg_state

pure real(rk) function soil_psi_from_se(s_id, i, se)
    integer, intent(in) :: s_id, i
    real(rk), intent(in) :: se
    real(rk) :: theta

    theta = soil_db(s_id)%t_res(i) + se * (soil_db(s_id)%t_sat(i) - soil_db(s_id)%t_res(i))
    soil_psi_from_se = vg_psi_from_theta(theta, soil_db(s_id)%vg(i)%a, soil_db(s_id)%vg(i)%n, soil_db(s_id)%vg(i)%m, &
                                       & soil_db(s_id)%t_res(i), soil_db(s_id)%t_sat(i), soil_db(s_id)%vg_smooth(i) )
end function soil_psi_from_se

pure real(rk) function sat_dt_dpsi(s_id, ly)
    integer, intent(in) :: s_id, ly

    ! Switching-style linearization for saturated nodes that are draining:
    ! keep the chosen retention law unchanged, but approximate the storage
    ! response needed to leave saturation with a secant over the smoothing band.
    ! This is consistent in spirit with the saturated/unsaturated switching
    ! literature (Diersch & Perrochet, 1999; Huang et al., 2005) while staying
    ! local to the Picard linearization.

    if (pars%psi_sat_smoothing_mm <= 0._rk) then
        sat_dt_dpsi = 0._rk
        return
    end if

    sat_dt_dpsi = (soil_db(s_id)%t_sat(ly) - soil_db(s_id)%vg_smooth(ly)%t_smooth_start) / pars%psi_sat_smoothing_mm
end function sat_dt_dpsi

! ---------------- ^ van Genuchten retention wrappers ^ ----------------

end module mod_soil
