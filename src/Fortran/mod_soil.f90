module mod_soil
    use mod_utility, only: rk, positive
    use mod_databases, only: soil_db, richards_constants
    use mod_settings, only: pars
    implicit none
    private
    public :: soil_layer_status, soil_status, initialize_pressure_head, &
            & soil_psi_from_se, &
            & soil_sat_drainage_capacity, mvg_state_from_cached, get_modif_vg_slope

    ! Near-saturation cutoff following SWAP 3.2 section 2.3:
    !   Kroes et al. (2008), Alterra Report 1649, section 2.3.
    !   Schaap, van Genuchten (2006), Vadose Zone J. 5, 27-34,
    !   doi:10.2136/vzj2005.0005
    !   Ippisch, Vogel, Bastian (2006), Adv. Water Resour. 29, 1780-1789,
    !   doi:10.1016/j.advwatres.2005.12.011
    ! SWAP uses a fixed air-entry value h_e = 4 cm and approaches theta(h)
    ! and C(h) by a cubic spline between 1.05*h_e and 0.95*h_e to preserve
    ! continuity. Internal pressure-head units here are mm.
    real(rk), parameter :: psi_air_entry_mm = 40._rk
    real(rk), parameter :: psi_spline_low = -1.05_rk * psi_air_entry_mm
    real(rk), parameter :: psi_spline_high = -0.95_rk * psi_air_entry_mm

type soil_layer_status
    real(rk) :: h                        ! current water content in the layer (mm)
    real(rk) :: psi                      ! current pressure head in the layer (mm)
    real(rk) :: k_expl                   ! fraction of the layer's thickness that is explored by roots
    real(rk) :: et_frac                  ! fraction of the total ET0 for the day that should be extracted from this layer
    real(rk), dimension(24) :: h_t_24 = 0._rk    ! transpiration out of the layer in the last 24 hours ! todo: eventually move all fluxes (h_t, h_e, h_inf, h_perc, h_runoff) somewhere else
    real(rk), dimension(24) :: h_perc_24 = 0._rk ! percolation out of the layer in the last 24 hours
end type
type soil_status
    real(rk) :: h_pond = 0._rk          ! ponding height (mm)
    real(rk) :: fw = 1._rk              ! fraction of soil surface that is wet
    real(rk) :: fe = 1._rk              ! fraction of soil surface that is exposed
    real(rk) :: t_average               ! average volumetric water content (theta) of the profile, weighted by et_frac
    real(rk) :: h_intercept             ! canopy interception in the current day
    real(rk) :: h_de = 0._rk            ! cumulative soil evaporation depletion since the last surface wetting event (FAO56 De)
    real(rk), dimension(24) :: h_e_24 = 0._rk   ! evaporation in the last 24 hours
    real(rk), dimension(24) :: h_inf_24 = 0._rk ! infiltration in the last 24 hours
    real(rk) :: h_runoff                ! Runoff in the current day
    type(soil_layer_status), allocatable :: lyr (:)
end type

contains

! Used to initialize the pressure head profile from the initial water content profile.
! During the simulation, the opposite is true: pressure head is the primary variable and water content is derived from it.
subroutine initialize_pressure_head(s_id, h_store, thickness, psi)
    integer, intent(in) :: s_id
    real(rk), intent(in) :: h_store(:), thickness(:)
    real(rk), intent(out) :: psi(:)

    integer :: i, nly
    real(rk) :: theta, se

    nly = size(h_store)

    do i = 1, nly
        theta = h_store(i) / thickness(i)

        ! Keep theta within admissible bounds before inverting retention
        theta = min(soil_db(s_id)%t_sat(i), max(soil_db(s_id)%t_res(i), theta))

        if (theta >= soil_db(s_id)%t_sat(i) - pars%h_converg / positive(thickness(i))) then
            ! Saturated (or numerically indistinguishable from saturated):
            ! initialize at zero pressure head
            psi(i) = 0._rk
        else
            se = (theta - soil_db(s_id)%t_res(i)) / &
                 positive(soil_db(s_id)%t_sat(i) - soil_db(s_id)%t_res(i))

            se = min(1._rk, max(tiny(1._rk), se))
            psi(i) = soil_psi_from_se(s_id, i, se)
        end if
    end do

end subroutine initialize_pressure_head

! ---------------- van Genuchten / Mualem-vG wrappers ----------------
! `mvg_` denotes the modified van Genuchten form used near saturation, with
! the SWAP-style air-entry normalization/splice described above.
pure real(rk) function vg_se_from_psi(psi, alpha, n, m)
    real(rk), intent(in) :: psi, alpha, n, m
    real(rk) :: x

    if (psi >= 0._rk) then
        vg_se_from_psi = 1._rk
    else
        x = alpha * abs(psi)
        vg_se_from_psi = (1._rk + x**n)**(-m)
    end if
end function vg_se_from_psi

pure real(rk) function vg_dtheta_dpsi(psi, alpha, n, m, theta_res, theta_sat)
    real(rk), intent(in) :: psi, alpha, n, m, theta_res, theta_sat
    real(rk) :: x, dsedpsi

    if (psi >= 0._rk) then
        vg_dtheta_dpsi = 0._rk
    else
        x = alpha * abs(psi)

        ! Se = (1 + (alpha*|psi|)^n)^(-m)
        ! For psi < 0, d|psi|/dpsi = -1, hence dSe/dpsi is positive.
        dsedpsi = m * n * alpha * x**(n-1._rk) * (1._rk + x**n)**(-m-1._rk)

        vg_dtheta_dpsi = (theta_sat - theta_res) * dsedpsi
    end if
end function vg_dtheta_dpsi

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

pure real(rk) function mvg_sc(alpha, n, m)
    real(rk), intent(in) :: alpha, n, m

    mvg_sc = (1._rk + (alpha * psi_air_entry_mm)**n)**(-m)
end function mvg_sc

pure real(rk) function mvg_se_from_psi(psi, alpha, n, m)
    real(rk), intent(in) :: psi, alpha, n, m
    real(rk) :: sc

    if (psi >= -psi_air_entry_mm) then
        mvg_se_from_psi = 1._rk
    else
        sc = mvg_sc(alpha, n, m)
        mvg_se_from_psi = vg_se_from_psi(psi, alpha, n, m) / sc
    end if
end function mvg_se_from_psi

pure real(rk) function mvg_dtheta_dpsi(psi, alpha, n, m, theta_res, theta_sat)
    real(rk), intent(in) :: psi, alpha, n, m, theta_res, theta_sat
    real(rk) :: sc

    if (psi >= -psi_air_entry_mm) then
        mvg_dtheta_dpsi = 0._rk
    else
        sc = mvg_sc(alpha, n, m)
        mvg_dtheta_dpsi = vg_dtheta_dpsi(psi, alpha, n, m, theta_res, theta_sat) / sc
    end if
end function mvg_dtheta_dpsi

! Cubic Hermite interpolation uses a single cubic polynomial that matches both the value and the slope at the two endpoints.
! Here it smooths the SWAP-like air-entry transition so theta(psi) and dtheta/dpsi stay continuous.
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

pure subroutine cubic_hermite_value(x, x1, x2, y1, dy1, y2, dy2, y)
    real(rk), intent(in) :: x, x1, x2, y1, dy1, y2, dy2
    real(rk), intent(out) :: y
    real(rk) :: dx, t
    real(rk) :: h00, h10, h01, h11

    dx = positive(x2 - x1)
    t = min(1._rk, max(0._rk, (x - x1) / dx))

    h00 =  2._rk*t**3 - 3._rk*t**2 + 1._rk
    h10 =        t**3 - 2._rk*t**2 + t
    h01 = -2._rk*t**3 + 3._rk*t**2
    h11 =        t**3 -       t**2

    y = h00 * y1 + h10 * dx * dy1 + h01 * y2 + h11 * dx * dy2
end subroutine cubic_hermite_value

pure subroutine mvg_theta_capacity_from_psi(psi, alpha, n, m, theta_res, theta_sat, theta, c_theta)
    real(rk), intent(in) :: psi, alpha, n, m, theta_res, theta_sat
    real(rk), intent(out) :: theta, c_theta
    real(rk) :: se
    real(rk) :: theta_lo, c_lo

    if (psi >= psi_spline_high) then
        theta = theta_sat
        c_theta = 0._rk
    else if (psi > psi_spline_low) then
        ! SWAP replaces the hard air-entry kink with a short splice band. We keep the modified van Genuchten curve
        ! below the band, the saturated limit above it, and bridge the two with a cubic Hermite interpolant.
        se = mvg_se_from_psi(psi_spline_low, alpha, n, m)
        theta_lo = theta_res + se * (theta_sat - theta_res)
        c_lo = mvg_dtheta_dpsi(psi_spline_low, alpha, n, m, theta_res, theta_sat)

        call cubic_hermite_value_and_slope(psi, psi_spline_low, psi_spline_high, &
                                         & theta_lo, c_lo, theta_sat, 0._rk,      &
                                         & theta, c_theta)
    else
        se = mvg_se_from_psi(psi, alpha, n, m)
        theta = theta_res + se * (theta_sat - theta_res)
        c_theta = mvg_dtheta_dpsi(psi, alpha, n, m, theta_res, theta_sat)
    end if
end subroutine mvg_theta_capacity_from_psi

pure real(rk) function mvg_psi_from_theta(theta, alpha, n, m, theta_res, theta_sat)
    real(rk), intent(in) :: theta, alpha, n, m, theta_res, theta_sat
    real(rk) :: theta_target, theta_lo, c_lo, theta_mid, c_mid
    real(rk) :: se_mod, sc, psi_lo, psi_hi, psi_mid
    integer :: iter

    theta_target = min(theta_sat, max(theta_res, theta))

    if (theta_target >= theta_sat) then
        mvg_psi_from_theta = 0._rk
        return
    end if

    call mvg_theta_capacity_from_psi(psi_spline_low, alpha, n, m,           &
                                   & theta_res, theta_sat, theta_lo, c_lo)

    if (theta_target >= theta_lo) then
        psi_lo = psi_spline_low
        psi_hi = psi_spline_high

        do iter = 1, 40
            psi_mid = 0.5_rk * (psi_lo + psi_hi)
            call mvg_theta_capacity_from_psi(psi_mid, alpha, n, m,          &
                                           & theta_res, theta_sat,          &
                                           & theta_mid, c_mid)
            if (theta_mid < theta_target) then
                psi_lo = psi_mid
            else
                psi_hi = psi_mid
            end if
        end do

        mvg_psi_from_theta = 0.5_rk * (psi_lo + psi_hi)
    else
        sc = mvg_sc(alpha, n, m)
        se_mod = (theta_target - theta_res) / positive(theta_sat - theta_res)
        se_mod = min(1._rk, max(tiny(1._rk), se_mod))
        mvg_psi_from_theta = vg_psi_from_se(se_mod * sc, alpha, n, m)
    end if
end function mvg_psi_from_theta

pure subroutine mvg_theta_from_cached(s_id, i, psi, theta)
    integer, intent(in) :: s_id, i
    real(rk), intent(in) :: psi
    real(rk), intent(out) :: theta
    real(rk) :: se
    real(rk) :: alpha, n, m, theta_res, theta_sat
    type(richards_constants) :: const

    alpha = soil_db(s_id)%vg(i)%a
    n = soil_db(s_id)%vg(i)%n
    m = soil_db(s_id)%vg(i)%m
    theta_res = soil_db(s_id)%t_res(i)
    theta_sat = soil_db(s_id)%t_sat(i)
    const = soil_db(s_id)%const(i)

    if (psi >= psi_spline_high) then
        theta = theta_sat
    else if (psi > psi_spline_low) then
        call cubic_hermite_value(psi, psi_spline_low, psi_spline_high,        &
                               & const%theta_lo, const%c_lo, theta_sat, 0._rk, &
                               & theta)
    else
        se = mvg_se_from_psi(psi, alpha, n, m)
        theta = theta_res + se * (theta_sat - theta_res)
    end if
end subroutine mvg_theta_from_cached

pure subroutine get_modif_vg_slope(s_id, lyr_n, psi, c_theta)
    integer, intent(in) :: s_id, lyr_n
    real(rk), intent(in) :: psi
    real(rk), intent(out) :: c_theta

    real(rk) :: theta_dummy
    real(rk) :: alpha, n, m, theta_res, theta_sat
    type(richards_constants) :: const

    alpha = soil_db(s_id)%vg(lyr_n)%a
    n = soil_db(s_id)%vg(lyr_n)%n
    m = soil_db(s_id)%vg(lyr_n)%m
    theta_res = soil_db(s_id)%t_res(lyr_n)
    theta_sat = soil_db(s_id)%t_sat(lyr_n)
    const = soil_db(s_id)%const(lyr_n)

    if (psi >= psi_spline_high) then
        c_theta = 0._rk
    else if (psi > psi_spline_low) then
        call cubic_hermite_value_and_slope(psi, psi_spline_low, psi_spline_high, &
                                         & const%theta_lo, const%c_lo, theta_sat, 0._rk, &
                                         & theta_dummy, c_theta)
    else
        c_theta = mvg_dtheta_dpsi(psi, alpha, n, m, theta_res, theta_sat) / const%sc
    end if
end subroutine get_modif_vg_slope

pure subroutine mvg_state_from_cached(s_id, lyr_n, psi, theta, kr)
    integer, intent(in) :: s_id, lyr_n
    real(rk), intent(in) :: psi
    real(rk), intent(out) :: theta, kr

    real(rk) :: theta_span, x, x_pow_n, inv_term, inv_pow_m, se_mod, f_se
    real(rk) :: alpha, n, m, l, theta_res, theta_sat
    type(richards_constants) :: const

    alpha = soil_db(s_id)%vg(lyr_n)%a
    n = soil_db(s_id)%vg(lyr_n)%n
    m = soil_db(s_id)%vg(lyr_n)%m
    l = pars%mualem_l
    theta_res = soil_db(s_id)%t_res(lyr_n)
    theta_sat = soil_db(s_id)%t_sat(lyr_n)
    const = soil_db(s_id)%const(lyr_n)

    theta_span = theta_sat - theta_res

    if (psi >= psi_spline_high) then
        theta = theta_sat
        kr = 1._rk
        return
    end if

    if (psi <= psi_spline_low .or. psi < -psi_air_entry_mm) then
        x = alpha * abs(psi)
        x_pow_n = x**n
        inv_term = 1._rk + x_pow_n
        inv_pow_m = inv_term**(-m)
    else
        x = 0._rk
        x_pow_n = 0._rk
        inv_term = 1._rk
        inv_pow_m = 1._rk
    end if

    if (psi > psi_spline_low) then
        call cubic_hermite_value(psi, psi_spline_low, psi_spline_high,        &
                               & const%theta_lo, const%c_lo, theta_sat, 0._rk, &
                               & theta)
    else
        se_mod = inv_pow_m / const%sc
        theta = theta_res + se_mod * theta_span
    end if

    if (psi >= -psi_air_entry_mm) then
        kr = 1._rk
    else
        se_mod = inv_pow_m / const%sc
        f_se = 1._rk - (x_pow_n / inv_term)**m
        kr = se_mod**l * (f_se / const%f_sc)**2
    end if
end subroutine mvg_state_from_cached

pure real(rk) function soil_psi_from_se(s_id, i, se)
    integer, intent(in) :: s_id, i
    real(rk), intent(in) :: se
    real(rk) :: theta

    theta = soil_db(s_id)%t_res(i) + se * (soil_db(s_id)%t_sat(i) - soil_db(s_id)%t_res(i))
    soil_psi_from_se = mvg_psi_from_theta(theta,              &
                                        & soil_db(s_id)%vg(i)%a,   &
                                        & soil_db(s_id)%vg(i)%n,   &
                                        & soil_db(s_id)%vg(i)%m,   &
                                        & soil_db(s_id)%t_res(i),  &
                                        & soil_db(s_id)%t_sat(i))
end function soil_psi_from_se

pure real(rk) function soil_sat_drainage_capacity(s_id, i)
    integer, intent(in) :: s_id, i
    real(rk) :: theta_edge

    ! Switching-style linearization for saturated nodes that are draining:
    ! keep the SWAP constitutive law unchanged, but approximate the storage
    ! response needed to leave saturation with a secant over the air-entry band.
    ! This is consistent in spirit with the saturated/unsaturated switching
    ! literature (Diersch & Perrochet, 1999; Huang et al., 2005) while staying
    ! local to the Picard linearization.
    call mvg_theta_from_cached(s_id, i, psi_spline_low, theta_edge)
    soil_sat_drainage_capacity = max(0._rk, soil_db(s_id)%t_sat(i) - theta_edge) / abs(psi_spline_low)
end function soil_sat_drainage_capacity
! ---------------- ^ van Genuchten / Mualem-vG wrappers ^ ----------------

end module mod_soil
