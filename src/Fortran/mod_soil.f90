module mod_soil
    use mod_utility, only: rk, lower_case, no_value, positive
    use mod_databases, only: soil_db
    use mod_settings, only: pars
    use mod_logger, only: logi, logw, loge
    implicit none
    private
    public :: soil_layer_status, soil_status, lyr_depth_mm, initialize_pressure_head_from_storage, &
            & soil_theta_from_psi, soil_capacity_from_psi, soil_k_from_psi, soil_psi_from_se

type soil_layer_status
    real(rk) :: h                        ! current water content in the layer (mm)
    real(rk) :: psi                      ! current pressure head in the layer (mm)
    real(rk) :: k_expl                   ! fraction of the layer's thickness that is explored by roots
    real(rk) :: et_frac                  ! fraction of the total ET0 for the day that should be extracted from this layer
    real(rk), dimension(24) :: h_t_24    ! transpiration out of the layer in the last 24 hours ! todo: eventually move all fluxes (h_t, h_e, h_inf, h_perc, h_capil, h_runoff) somewhere else
    real(rk), dimension(24) :: h_perc_24 ! percolation out of the layer in the last 24 hours
    real(rk), dimension(24) :: h_capil_24  ! layer's capillary uptake in the last 24 hours
end type
type soil_status
    real(rk) :: h_pond                  ! ponding height (mm)
    real(rk) :: fw                      ! fraction of soil surface that is wet
    real(rk) :: fe                      ! fraction of soil surface that is exposed
    real(rk) :: t_average               ! average volumetric water content (theta) of the profile, weighted by et_frac
    real(rk), dimension(24) :: h_e_24   ! evaporation in the last 24 hours
    real(rk), dimension(24) :: h_inf_24 ! infiltration in the last 24 hours
    real(rk) :: h_runoff                ! Runoff in the current day
    type(soil_layer_status), allocatable :: lyr (:)
end type

contains

! todo: improve performance?
! Calculates the total depth (m) of a soil layer at its top/bottom/center
function lyr_depth_mm(s_id, lyr_n, which) result(z_m)
    integer, intent(in) :: s_id, lyr_n
    character(len=*), intent(in) :: which
    real(rk) :: z_m

    real(rk) :: z_top, z_bot
    integer :: k

    ! --- bottom depth ---
    z_bot = 0._rk
    do k = 1, lyr_n
        z_bot = z_bot + soil_db(s_id)%thickness(k)
    end do

    ! --- top depth ---
    z_top = z_bot - soil_db(s_id)%thickness(lyr_n)

    select case (trim(lower_case(which)))
    case ("bottom", "bot", "b")
        z_m = z_bot
    case ("top", "t")
        z_m = z_top
    case ("center", "centre", "mid", "middle", "c")
        z_m = 0.5_rk * (z_top + z_bot)
    case default
        call loge("layer_depth_m: invalid 'which' = '" // trim(which) // "'")
        z_m = no_value
    end select
end function lyr_depth_mm

subroutine initialize_pressure_head_from_storage(s_id, h_store, thickness, psi)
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

end subroutine initialize_pressure_head_from_storage

! ---------------- van Genuchten / Mualem-vG wrappers ----------------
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

pure real(rk) function vg_kr_from_psi(psi, alpha, n, m, l)
    real(rk), intent(in) :: psi, alpha, n, m, l
    real(rk) :: se, term

    if (psi >= 0._rk) then
        vg_kr_from_psi = 1._rk
    else
        se = vg_se_from_psi(psi, alpha, n, m)
        se = min(1._rk, max(0._rk, se))

        ! Mualem-van Genuchten relative conductivity
        term = 1._rk - (1._rk - se**(1._rk / m))**m
        vg_kr_from_psi = se**l * term**2
    end if
end function vg_kr_from_psi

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

pure real(rk) function soil_theta_from_psi(s_id, i, psi)
    integer, intent(in) :: s_id, i
    real(rk), intent(in) :: psi
    real(rk) :: se

    if (psi >= 0._rk) then
        soil_theta_from_psi = soil_db(s_id)%t_sat(i)
    else
        se = vg_se_from_psi(psi,                               &
                          & soil_db(s_id)%vg(i)%a,             &
                          & soil_db(s_id)%vg(i)%n,             &
                          & soil_db(s_id)%vg(i)%m)

        soil_theta_from_psi = soil_db(s_id)%t_res(i) +         &
                            & se * (soil_db(s_id)%t_sat(i) - soil_db(s_id)%t_res(i))
    end if
end function soil_theta_from_psi

pure real(rk) function soil_capacity_from_psi(s_id, i, psi)
    integer, intent(in) :: s_id, i
    real(rk), intent(in) :: psi

    if (psi >= 0._rk) then
        soil_capacity_from_psi = 0._rk
    else
        soil_capacity_from_psi = vg_dtheta_dpsi(psi,           &
                                              & soil_db(s_id)%vg(i)%a,     &
                                              & soil_db(s_id)%vg(i)%n,     &
                                              & soil_db(s_id)%vg(i)%m,     &
                                              & soil_db(s_id)%t_res(i),    &
                                              & soil_db(s_id)%t_sat(i))
    end if
end function soil_capacity_from_psi

pure real(rk) function soil_k_from_psi(s_id, i, psi, k_sat)
    integer, intent(in) :: s_id, i
    real(rk), intent(in) :: psi, k_sat

    if (psi >= 0._rk) then
        soil_k_from_psi = k_sat
    else
        soil_k_from_psi = k_sat * vg_kr_from_psi(psi,          &
                                               & soil_db(s_id)%vg(i)%a,     &
                                               & soil_db(s_id)%vg(i)%n,     &
                                               & soil_db(s_id)%vg(i)%m,     &
                                               & pars%mualem_l)
    end if
end function soil_k_from_psi

pure real(rk) function soil_psi_from_se(s_id, i, se)
    integer, intent(in) :: s_id, i
    real(rk), intent(in) :: se

    soil_psi_from_se = vg_psi_from_se(se,                      &
                                    & soil_db(s_id)%vg(i)%a,     &
                                    & soil_db(s_id)%vg(i)%n,     &
                                    & soil_db(s_id)%vg(i)%m)
end function soil_psi_from_se
! ---------------- ^ van Genuchten / Mualem-vG wrappers ^ ----------------

end module mod_soil
