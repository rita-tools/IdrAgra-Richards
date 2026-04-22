module mod_richards
use mod_settings, only: pars
use mod_databases, only: soil_db
use mod_utility, only: rk, positive
use mod_logger, only: loge, logw, logi
use mod_soil, only: mvg_state_from_cached, get_modif_vg_slope, soil_sat_drainage_capacity
implicit none
private
public :: build_hydraulic_state, build_soil_fluxes, assemble_linear_system, solve_richards, evaluate_current_state,       &
        & damp_richards_solution, compute_water_balance_residuals, compute_modified_picard_balance_residuals, update_psi, &
        & compute_storage_slope

real(rk), parameter :: psi_face_blend = 10._rk ! [mm] smooth transition band for interface conductivity around saturation
real(rk), parameter :: omega_aitken_min = 0.05_rk ! [-] lower bound for adaptive damping seeds

contains

! Gets water content, total hydraulic head, and actual hydraulic conductivity from psi for each layer.
! Conductivity is assumed constant (i.e., is "frozen") during the current Picard iteration.
subroutine build_hydraulic_state(s_id, psi, thickness, k_sat, z_mid, h, head, k_act)
    integer, intent(in) :: s_id
    real(rk), intent(in) :: psi(:), thickness(:), k_sat(:), z_mid(:)
    real(rk), intent(out) :: h(:)      ! Water content per layer [mm]
    real(rk), intent(out) :: head(:)   ! Total hydraulic head at layer midpoints [mm] (i.e. pressure + elevation)
    real(rk), intent(out) :: k_act(:)  ! Actual hydraulic conductivity at layer midpoints [mm/hr]

    integer :: i, nly
    real(rk) :: t, kr

    nly = size(psi)
    do i = 1, nly

        ! Evaluates constitutive relations once per node and reuse the results
        call mvg_state_from_cached(s_id, i, psi(i), t, kr)

        h(i) = t * thickness(i)
        k_act(i) = k_sat(i) * kr
        head(i) = z_mid(i) + psi(i)

    end do

end subroutine build_hydraulic_state

! This term represents the change in water content with respect to psi [mm/mm]
!   Below saturation this is basically the tangent of the van Genuchten curve at this point;
!   at saturation it is either 0 (h should no longer change with psi) or a small positive value used as a numerical regularization trick.
! (we assume storage_slope doesn't change during the iteration, i.e. that the relationship between
!  storage and head is linear. Otherwise we couldn't solve Richards' equation as a linear system!)
subroutine compute_storage_slope(s_id, psi, thickness, q_face, sink, storage_slope)
    integer, intent(in) :: s_id
    real(rk), intent(in) :: psi(:), thickness(:), q_face(:), sink(:)
    real(rk), intent(out) :: storage_slope(:)

    integer :: i, nly
    real(rk) :: theta_slope, net_layer_in

    nly = size(psi)
    do i = 1, nly

        if (psi(i) < 0._rk) then
            ! Unpressurized* case: local slope of the van Genuchten curve
            call get_modif_vg_slope(s_id, i, psi(i), theta_slope)
            storage_slope(i) = thickness(i) * theta_slope

        else
            ! Pressurized* case: 0 by default (h no longer changes with psi at saturation)
            storage_slope(i) = 0._rk

            ! Correction for layers that are saturated but are trying to dry out during this iteration
            net_layer_in = q_face(i) - q_face(i+1) - sink(i)
            if (net_layer_in + pars%h_converg < 0._rk) then
                storage_slope(i) = soil_sat_drainage_capacity(s_id, i) * thickness(i)
            end if

        end if
    end do
! *: Note that this is not equivalent to "saturated" and "unsaturated", because we are using psi = -psi_air_entry_mm as that threshold.
end subroutine compute_storage_slope

! Calculates the fluxes within soil layers and exchanges with the top and bottom boundaries (positive downwards)
subroutine build_soil_fluxes(thickness, z_mid, head, k_node, k_sat, h_pond_mean, h_inf_pot, use_head_bottom, z_wt, q_face)

    real(rk), intent(in) :: thickness(:), z_mid(:), head(:), k_node(:), k_sat(:)
    real(rk), intent(in) :: h_pond_mean, h_inf_pot, z_wt
    logical, intent(in) :: use_head_bottom
    real(rk), intent(out) :: q_face(:)

    integer :: i, nly
    real(rk) :: delta_z, k_face, psi_bot
    real(rk) :: psi_top, lambda_up, lambda_dn, grav_up, grav_dn

    nly = size(head)

    ! q_face(1): top boundary into layer 1
    if (h_inf_pot > 0._rk) then
        psi_top = head(1) - z_mid(1)
        call surface_boundary_terms(thickness(1), z_mid(1), psi_top, k_node(1), k_sat(1), &
                                  & h_pond_mean, h_inf_pot, lambda_up, grav_up, q_face(1) )
    else
        q_face(1) = 0._rk
    end if

    ! q_face(i+1): from layer i into layer i+1
    do i = 1, nly-1
        delta_z = abs(z_mid(i) - z_mid(i+1))
        k_face = interface_k(k_node(i), k_node(i+1), 0.5_rk*thickness(i), 0.5_rk*thickness(i+1), &
                           & head(i) - z_mid(i), head(i+1) - z_mid(i+1)                          )
        q_face(i+1) = k_face * (head(i) - head(i+1)) / delta_z
    end do

    ! q_face(nly+1): from layer nly to bottom boundary (out of the profile)
    psi_bot = head(nly) - z_mid(nly)
    call bottom_boundary_terms(thickness(nly), z_mid(nly), psi_bot, k_node(nly), k_sat(nly), &
                             & use_head_bottom, z_wt, lambda_dn, grav_dn, q_face(nly+1))

end subroutine build_soil_fluxes

! We start from the idea that, for each layer:
!   h_new(i) ≈ h(i) + storage_slope(i) * (psi_new(i) - psi(i))
! And that our water balance is:
!   h_new(i) = h_0(i) + dt * (q_up - q_dn) - sink(i)

! If we substitute h_new between these two equations, we can rearrange to get:
! storage_slope(i)*psi_new(i) = h_0(i) - h(i) + storage_slope(i)*psi(i) + dt * (q_up - q_dn) - sink(i)

! After substituting the expressions for q_up and q_dn, we get for each layer an equation of the form:
!     (-dt*lambda_up) * psi_new(i-1)
!   + (C(i) + dt*(lambda_up + lambda_dn)) * psi_new(i)
!   + (-dt*lambda_dn) * psi_new(i+1)
!   =
!   h_0(i) - h(i) + C(i)*psi(i) - sink(i) + dt*(grav_up - grav_dn)   [<--- known terms, i.e. the "right-hand side"]

! or, more concisely:
!   a(i)*psi_new(i-1) + b(i)*psi_new(i) + c(i)*psi_new(i+1) = rhs(i)
! Here we create and solve the linear system made of these equations for all layers at once.
subroutine solve_richards(dt_hr, h_0, h, psi, thickness, z_mid, k, k_sat, storage_slope,    &
                        & h_pond_mean, h_inf_pot, use_head_bottom, z_wt, sink, psi_richards)
    real(rk), intent(in) :: dt_hr, h_pond_mean, h_inf_pot, z_wt
    real(rk), intent(in) :: h_0(:), h(:), psi(:), thickness(:), z_mid(:)
    real(rk), intent(in) :: k(:), k_sat(:), storage_slope(:), sink(:)
    logical, intent(in) :: use_head_bottom
    real(rk), intent(out) :: psi_richards(:)

    real(rk) :: a(size(h_0)), b(size(h_0)), c(size(h_0)), rhs(size(h_0))

    ! Obtains the a, b, c and rhs coefficients of the system
    call assemble_linear_system(dt_hr, h_0, h, psi, thickness, z_mid, k, k_sat, storage_slope,   &
                              & h_pond_mean, h_inf_pot, use_head_bottom, z_wt, sink, a, b, c, rhs)

    ! Solves the system to get the new state
    call ensure_system_is_solvable(a, b, c, rhs, psi)
    call solve_tridiagonal(a, b, c, rhs, psi_richards)

end subroutine solve_richards

subroutine ensure_system_is_solvable(a, b, c, rhs, psi_ref)
    real(rk), intent(inout) :: a(:), b(:), c(:), rhs(:)
    real(rk), intent(in) :: psi_ref(:)

    integer :: i, n
    real(rk) :: scale, tol
    logical :: is_gauge_singular
    integer, save :: gauge_warn_count = 0

    n = size(b)
    scale = max(1._rk, maxval(abs(a) + abs(b) + abs(c)))
    tol = sqrt(epsilon(1._rk)) * scale

    ! If every row sum is ~0, the matrix behaves like a pure conductance
    ! Laplacian with no Dirichlet-like anchor: only head differences are
    ! determined, so the absolute psi level has a constant-offset nullspace.
    is_gauge_singular = .true.

    if (n == 1) then
        is_gauge_singular = abs(b(1)) <= tol
    else
        if (abs(b(1) + c(1)) > tol) is_gauge_singular = .false.

        do i = 2, n-1
            if (abs(a(i) + b(i) + c(i)) > tol) then
                is_gauge_singular = .false.
                exit
            end if
        end do

        if (is_gauge_singular) then
            if (abs(a(n) + b(n)) > tol) is_gauge_singular = .false.
        end if
    end if

    if (.not. is_gauge_singular) return

    ! Fix the gauge by pinning the first node to the previous iterate. This
    ! removes the nullspace without altering the physically relevant head
    ! differences in the zero-capacity / flux-only-boundary corner case.
    if (gauge_warn_count == 0) then
        call logw("Richards solver detected a gauge-singular saturated state: active layers have essentially zero storage &
                 &and the profile has no fixed-head reference. To prevent numerical failure, the first layer's pressure head &
                 &is fixed to its previous value for this iteration. Further identical warnings will be suppressed.")
    end if
    gauge_warn_count = gauge_warn_count + 1
    a(1) = 0._rk
    b(1) = 1._rk
    c(1) = 0._rk
    rhs(1) = psi_ref(1)
end subroutine ensure_system_is_solvable

subroutine assemble_linear_system(dt_hr, h_0, h, psi, thickness, z_mid, k, k_sat, storage_slope,    &
                                & h_pond_mean, h_inf_pot, use_head_bottom, z_wt, sink, a, b, c, rhs)
    real(rk), intent(in) :: dt_hr, h_pond_mean, h_inf_pot, z_wt
    real(rk), intent(in) :: h_0(:), h(:), psi(:), thickness(:), z_mid(:), k(:), k_sat(:), storage_slope(:), sink(:)
    logical, intent(in) :: use_head_bottom
    real(rk), intent(out) :: a(:), b(:), c(:) ! Sub-diagonal, diagonal, and super-diagonal of the tridiagonal linear system.
                                              ! Can be thought of as:
                                              ! a(i) = interaction with the layer above
                                              ! b(i) = how the layer responds to changes in its own psi (water storage + interactions with both interfaces)
                                              ! c(i) = interaction with the layer below
    real(rk), intent(out) :: rhs(:) ! "Right-hand side" vector of the linear system.
                                    ! Can be thought of as the unbalance in the water balance that we are trying to correct by updating psi.
                                    ! It is known, i.e. it doesn't depend on the unknown new state (psi_richards)
    integer :: i, nly
    real(rk) :: delta_z_up, delta_z_dn, head_top_iter, k_top_face
    real(rk) :: lambda_up, lambda_dn ! [/hr] Conductances in the top and bottom interfaces of a layer.
                                     ! They quantify how strongly the fluxes through those interfaces depend on head gradients.
    real(rk) :: grav_up, grav_dn ! Pressure-independent contributions to the fluxes in the top and bottom interfaces of a layer.
                                 ! Notice how, since these don't depend on psi, they are part of the rhs (i.e. the known terms).

    nly = size(h_0)

    ! Special case for a single-layer profile
    if (nly == 1) then
        head_top_iter = z_mid(1) + psi(1)

        if (h_inf_pot > 0._rk) then
            call surface_boundary_terms(thickness(1), z_mid(1), psi(1), k(1), k_sat(1),       &
                                      & h_pond_mean, h_inf_pot, lambda_up, grav_up, k_top_face)
        else
            lambda_up = 0._rk
            grav_up = 0._rk
        end if

        call bottom_boundary_terms(thickness(1), z_mid(1), psi(1), k(1), k_sat(1), &
                                 & use_head_bottom, z_wt, lambda_dn, grav_dn)

        b(1) = storage_slope(1) + dt_hr * (lambda_up + lambda_dn)
        rhs(1) = h_0(1) - h(1) + storage_slope(1) * psi(1) - sink(1) + dt_hr * (grav_up - grav_dn)
        return
    end if

    ! top row (i.e. layer 1)
    delta_z_dn = abs(z_mid(1) - z_mid(2))
    lambda_dn = interface_k(k(1), k(2), 0.5_rk*thickness(1), 0.5_rk*thickness(2), psi(1), psi(2)) / delta_z_dn
    grav_dn = lambda_dn * (z_mid(1) - z_mid(2))

    head_top_iter = z_mid(1) + psi(1)
    if (h_inf_pot > 0._rk) then
        call surface_boundary_terms(thickness(1), z_mid(1), psi(1), k(1), k_sat(1),       &
                                  & h_pond_mean, h_inf_pot, lambda_up, grav_up, k_top_face)
    else
        lambda_up = 0._rk
        grav_up = 0._rk
    end if

    a(1) = 0._rk
    b(1) = storage_slope(1) + dt_hr * (lambda_up + lambda_dn)
    c(1) = -dt_hr * lambda_dn
    rhs(1) = h_0(1) - h(1) + storage_slope(1) * psi(1) - sink(1) + dt_hr * (grav_up - grav_dn)

    ! interior rows (i.e. layers 2 to nly-1)
    do i = 2, nly-1
        delta_z_up = abs(z_mid(i-1) - z_mid(i)  )
        delta_z_dn = abs(z_mid(i)   - z_mid(i+1))

        lambda_up = interface_k(k(i-1), k(i),   0.5_rk*thickness(i-1), 0.5_rk*thickness(i),   psi(i-1), psi(i))   / delta_z_up
        lambda_dn = interface_k(k(i),   k(i+1), 0.5_rk*thickness(i),   0.5_rk*thickness(i+1), psi(i),   psi(i+1)) / delta_z_dn

        grav_up = lambda_up * (z_mid(i-1) - z_mid(i))
        grav_dn = lambda_dn * (z_mid(i) - z_mid(i+1))

        a(i) = -dt_hr * lambda_up
        b(i) =  storage_slope(i) + dt_hr * (lambda_up + lambda_dn)
        c(i) = -dt_hr * lambda_dn
        rhs(i) = h_0(i) - h(i) + storage_slope(i) * psi(i) - sink(i) + dt_hr * (grav_up - grav_dn)
    end do

    ! bottom row (i.e. layer nly)
    delta_z_up = abs(z_mid(nly-1) - z_mid(nly))
    lambda_up = interface_k(k(nly-1), k(nly), 0.5_rk*thickness(nly-1), 0.5_rk*thickness(nly), &
                          & psi(nly-1), psi(nly)) / delta_z_up
    grav_up = lambda_up * (z_mid(nly-1) - z_mid(nly))

    call bottom_boundary_terms(thickness(nly), z_mid(nly), psi(nly), k(nly), k_sat(nly), &
                             & use_head_bottom, z_wt, lambda_dn, grav_dn)

    a(nly) = -dt_hr * lambda_up
    b(nly) = storage_slope(nly) + dt_hr * (lambda_up + lambda_dn)
    c(nly) = 0._rk
    rhs(nly) = h_0(nly) - h(nly) + storage_slope(nly) * psi(nly) - sink(nly) + dt_hr * (grav_up - grav_dn)

end subroutine assemble_linear_system

subroutine solve_tridiagonal(a, b, c, rhs, x)
    real(rk), intent(in)  :: a(:), b(:), c(:), rhs(:)
    real(rk), intent(out) :: x(:)

    integer :: i, n
    real(rk) :: cp(size(rhs)), dp(size(rhs)), denom

    n = size(rhs)

    cp(1) = c(1) / b(1)
    dp(1) = rhs(1) / b(1)

    do i = 2, n
        denom = b(i) - a(i) * cp(i-1)
        cp(i) = merge(c(i) / denom, 0._rk, i < n)
        dp(i) = (rhs(i) - a(i) * dp(i-1)) / denom
    end do

    x(n) = dp(n)
    do i = n-1, 1, -1
        x(i) = dp(i) - cp(i) * x(i+1)
    end do
end subroutine solve_tridiagonal

subroutine evaluate_current_state(dt_hr, h_0, h_state, thickness, z_mid, head_state, k_state, k_sat, h_pond0, &
                                & h_pond_sub0, h_pond_mean, h_inf_pot, h_e_pond, q_top_supply,               &
                                & use_head_bottom, z_wt, sink, q_face_step, balance_residual_lyr,            &
                                & total_balance_residual, global_residual, resid_tolerance                   )

    real(rk), intent(in) :: dt_hr, h_pond0, h_pond_sub0, h_pond_mean, h_inf_pot, h_e_pond, q_top_supply, z_wt
    real(rk), intent(in) :: h_0(:), h_state(:), thickness(:), z_mid(:), head_state(:), k_state(:), k_sat(:), sink(:)
    logical, intent(in) :: use_head_bottom
    real(rk), intent(out) :: q_face_step(:), balance_residual_lyr(:), total_balance_residual
    real(rk), intent(out) :: global_residual, resid_tolerance
    real(rk) :: q_face_rate(size(q_face_step)), h_pond_state

    ! Evaluates a hydraulic state as a full physical balance candidate
    call build_soil_fluxes(thickness, z_mid, head_state, k_state, k_sat, h_pond_mean, &
                         & q_top_supply, use_head_bottom, z_wt, q_face_rate           )

    q_face_step(:) = q_face_rate(:) * dt_hr
    q_face_step(1) = max(0._rk, q_face_step(1))
    h_pond_state = max(0._rk, h_pond_sub0 + h_inf_pot - h_e_pond - q_face_step(1))

    call compute_water_balance_residuals(h_0, h_state, h_pond0, h_pond_state, h_inf_pot, h_e_pond, sink,  &
                                       & q_face_step, balance_residual_lyr, total_balance_residual)

    global_residual = max(maxval(abs(balance_residual_lyr)), abs(total_balance_residual))
    resid_tolerance = 1.e-6_rk + 1.e-3_rk * max(global_residual, pars%h_converg)

end subroutine evaluate_current_state

subroutine choose_relaxation_seed(h_pond_mean, h_inf_pot, psi_old, picard_correction, prev_picard_correction, prev_omega, &
                                & has_aitken_history, omega_seed                                                  )
    real(rk), intent(in) :: h_pond_mean, h_inf_pot, psi_old(:), picard_correction(:), prev_picard_correction(:)
    real(rk), intent(in) :: prev_omega
    logical, intent(in) :: has_aitken_history
    real(rk), intent(out) :: omega_seed

    real(rk) :: omega_fallback

    omega_fallback = base_relaxation_seed(h_pond_mean, h_inf_pot, psi_old)
    omega_seed = omega_fallback

    if (.not. has_aitken_history) return
    if (size(prev_picard_correction) /= size(picard_correction)) return

    omega_seed = aitken_relaxation_seed(prev_picard_correction, picard_correction, prev_omega, omega_fallback)
end subroutine choose_relaxation_seed

real(rk) function base_relaxation_seed(h_pond_mean, h_inf_pot, psi_old)
    real(rk), intent(in) :: h_pond_mean, h_inf_pot, psi_old(:)

    base_relaxation_seed = pars%psi_relax

    ! Drying / redistribution without ponding is usually only mildly nonlinear.
    ! In that regime a fixed strong under-relaxation can slow Picard convergence
    ! so much that we exhaust the iteration budget even though the iterates are
    ! moving monotonically toward the solution. Keep the user-configured damping
    ! as the initial seed for ponded or pressurized states, but allow a full
    ! trial step for fully unpressurized profiles.
    if (h_pond_mean <= 0._rk .and. h_inf_pot <= 0._rk .and. maxval(psi_old(:)) <= 0._rk) base_relaxation_seed = 1._rk
end function base_relaxation_seed

real(rk) function aitken_relaxation_seed(prev_picard_correction, picard_correction, prev_omega, omega_fallback)
    real(rk), intent(in) :: prev_picard_correction(:), picard_correction(:), prev_omega, omega_fallback

    real(rk) :: correction_delta(size(picard_correction))
    real(rk) :: denom, omega_candidate

    aitken_relaxation_seed = omega_fallback
    if (prev_omega <= 0._rk) return

    correction_delta(:) = picard_correction(:) - prev_picard_correction(:)
    denom = dot_product(correction_delta(:), correction_delta(:))
    if (denom <= tiny(1._rk)) return

    omega_candidate = -prev_omega * dot_product(prev_picard_correction(:), correction_delta(:)) / denom
    if (omega_candidate /= omega_candidate) return

    ! Dynamic Aitken relaxation updates only the scalar damping factor while
    ! keeping the Picard/Richards search direction unchanged.
    aitken_relaxation_seed = min(1._rk, max(omega_aitken_min, omega_candidate))
end function aitken_relaxation_seed

subroutine damp_richards_solution(dt_hr, s_id, h_0, h_old, psi_old, thickness, z_mid, k_old, k_sat, storage_slope_old,          &
                                 & h_pond0, h_pond_sub0, h_pond_mean, h_inf_pot, h_e_pond, q_top_supply, use_head_bottom, z_wt, &
                                 & sink, psi_richards, prev_picard_correction, prev_omega, has_aitken_history,                   &
                                 & current_balance_norm, resid_tol, psi_new, h_new, head_new, k_new,                             &
                                 & q_face_step_new, h_pond_new, storage_change_pic, balance_residual_picard_lyr, soil_change_pic,&
                                 & total_balance_residual_pic, balance_residual_lyr, total_balance_residual,                    &
                                 & omega_selected, line_search_iter_selected, used_best_fallback, selected_balance_norm,         &
                                 & best_balance_norm_out, max_dpsi_raw, max_dpsi_selected                                        )

    real(rk), intent(in) :: dt_hr
    integer, intent(in) :: s_id
    real(rk), intent(in) :: h_0(:), h_old(:), psi_old(:), thickness(:), z_mid(:)
    real(rk), intent(in) :: k_old(:), k_sat(:), storage_slope_old(:)
    real(rk), intent(in) :: h_pond0, h_pond_sub0, h_pond_mean, h_inf_pot, h_e_pond, q_top_supply, z_wt
    real(rk), intent(in) :: sink(:), psi_richards(:), current_balance_norm, resid_tol
    logical, intent(in) :: use_head_bottom
    real(rk), intent(inout) :: prev_picard_correction(:), prev_omega
    logical, intent(inout) :: has_aitken_history
    real(rk), intent(out) :: psi_new(:), h_new(:), head_new(:), k_new(:)
    real(rk), intent(out) :: q_face_step_new(:)
    real(rk), intent(out) :: h_pond_new
    real(rk), intent(out) :: storage_change_pic(:), balance_residual_picard_lyr(:)
    real(rk), intent(out) :: soil_change_pic, total_balance_residual_pic
    real(rk), intent(out) :: balance_residual_lyr(:), total_balance_residual
    real(rk), intent(out) :: omega_selected, selected_balance_norm, best_balance_norm_out
    real(rk), intent(out) :: max_dpsi_raw, max_dpsi_selected
    integer, intent(out) :: line_search_iter_selected
    logical, intent(out) :: used_best_fallback

    real(rk) :: psi_best(size(psi_old))
    real(rk) :: h_best(size(h_old)), head_best(size(h_old)), k_best(size(k_old))
    real(rk) :: q_face_step_best(size(q_face_step_new))
    real(rk) :: storage_change_picard_best(size(storage_change_pic))
    real(rk) :: balance_residual_best(size(balance_residual_lyr))
    real(rk) :: balance_residual_picard_best(size(balance_residual_picard_lyr))
    real(rk) :: h_pond_best, soil_change_picard_best, total_balance_residual_best
    real(rk) :: total_balance_residual_picard_best, omega, omega_seed, omega_best
    real(rk) :: candidate_balance_norm, best_balance_norm, candidate_resid_tol
    real(rk) :: picard_correction(size(psi_old))
    integer :: ls_iter, ls_iter_best
    logical :: accepted_step, is_best_candidate, is_acceptable

    accepted_step = .false.
    best_balance_norm = huge(1._rk)
    omega_best = 0._rk
    ls_iter_best = 0
    omega_selected = 0._rk
    line_search_iter_selected = 0
    used_best_fallback = .false.
    selected_balance_norm = huge(1._rk)
    picard_correction(:) = psi_richards(:) - psi_old(:)
    max_dpsi_raw = maxval(abs(picard_correction(:)))
    max_dpsi_selected = 0._rk

    call choose_relaxation_seed(h_pond_mean, h_inf_pot, psi_old, picard_correction, prev_picard_correction, prev_omega, &
                              & has_aitken_history, omega_seed                                                 )
    omega = omega_seed

    ! Defensive fallback for the rare case every trial state turns invalid
    psi_best(:) = psi_old(:)
    h_best(:) = h_old(:)
    head_best(:) = z_mid(:) + psi_old(:)
    k_best(:) = k_old(:)
    q_face_step_best(:) = 0._rk
    h_pond_best = max(0._rk, h_pond_sub0 + h_inf_pot - h_e_pond)
    storage_change_picard_best(:) = 0._rk
    balance_residual_best(:) = 0._rk
    balance_residual_picard_best(:) = 0._rk
    soil_change_picard_best = 0._rk
    total_balance_residual_best = 0._rk
    total_balance_residual_picard_best = 0._rk

    ! Decides whether to accept psi_richards entirely (omega = 1) or to blend it with psi_old (omega < 1)
    do ls_iter = 1, 8

        ! Blends psi_old and psi_richards (according to omega) to get psi_new
        call update_psi(psi_old, psi_richards, omega, psi_new)
        call build_hydraulic_state(s_id, psi_new, thickness, k_sat, z_mid, h_new, head_new, k_new)
        call evaluate_current_state(dt_hr, h_0, h_new, thickness, z_mid, head_new, k_new, k_sat,            &
                                  & h_pond0, h_pond_sub0, h_pond_mean, h_inf_pot, h_e_pond, q_top_supply, &
                                  & use_head_bottom, z_wt, sink, q_face_step_new, balance_residual_lyr,   &
                                  & total_balance_residual, candidate_balance_norm, candidate_resid_tol)
        h_pond_new = max(0._rk, h_pond_sub0 + h_inf_pot - h_e_pond - q_face_step_new(1))
        is_best_candidate = (candidate_balance_norm < best_balance_norm)
        is_acceptable = (candidate_balance_norm <= current_balance_norm + resid_tol .or. &
                         candidate_balance_norm <= pars%h_converg)

        if (is_best_candidate .or. is_acceptable) then
            call compute_modified_picard_balance_residuals(h_0, h_old, psi_old, psi_new, storage_slope_old, &
                                                         & h_pond0, h_pond_new, h_inf_pot, h_e_pond, &
                                                         & sink, q_face_step_new,                      &
                                                         & storage_change_pic,                      &
                                                         & balance_residual_picard_lyr,             &
                                                         & soil_change_pic,                         &
                                                         & total_balance_residual_pic)
        end if

        if (is_best_candidate) then
            best_balance_norm = candidate_balance_norm
            omega_best = omega
            ls_iter_best = ls_iter
            psi_best(:) = psi_new(:)
            h_best(:) = h_new(:)
            head_best(:) = head_new(:)
            k_best(:) = k_new(:)
            q_face_step_best(:) = q_face_step_new(:)
            h_pond_best = h_pond_new
            storage_change_picard_best(:) = storage_change_pic(:)
            balance_residual_best(:) = balance_residual_lyr(:)
            balance_residual_picard_best(:) = balance_residual_picard_lyr(:)
            soil_change_picard_best = soil_change_pic
            total_balance_residual_best = total_balance_residual
            total_balance_residual_picard_best = total_balance_residual_pic
        end if

        if (is_acceptable) then
            accepted_step = .true.
            omega_selected = omega
            line_search_iter_selected = ls_iter
            selected_balance_norm = candidate_balance_norm
            exit
        end if

        omega = 0.5_rk * omega
    end do

    if (.not. accepted_step) then
        used_best_fallback = .true.
        psi_new(:) = psi_best(:)
        h_new(:) = h_best(:)
        head_new(:) = head_best(:)
        k_new(:) = k_best(:)
        q_face_step_new(:) = q_face_step_best(:)
        h_pond_new = h_pond_best
        storage_change_pic(:) = storage_change_picard_best(:)
        balance_residual_lyr(:) = balance_residual_best(:)
        balance_residual_picard_lyr(:) = balance_residual_picard_best(:)
        soil_change_pic = soil_change_picard_best
        total_balance_residual = total_balance_residual_best
        total_balance_residual_pic = total_balance_residual_picard_best
        omega_selected = omega_best
        line_search_iter_selected = ls_iter_best
        selected_balance_norm = best_balance_norm
    end if

    best_balance_norm_out = best_balance_norm
    max_dpsi_selected = maxval(abs(psi_new(:) - psi_old(:)))
    prev_picard_correction(:) = picard_correction(:)
    prev_omega = omega_selected
    has_aitken_history = .true.

end subroutine damp_richards_solution

subroutine update_psi(psi_old, psi_richards, omega, psi_new)
    real(rk), intent(in) :: psi_old(:), psi_richards(:), omega
    real(rk), intent(out) :: psi_new(:)

    psi_new(:) = psi_old(:) + omega * (psi_richards(:) - psi_old(:))

    ! A pressurized layer can't dry out in a single iteration;
    ! instead, it can reach psi = 0 and wait the next iteration to start drying out from there.
    ! This is more numerically stable than allowing psi to jump directly from positive to negative values.
    where (psi_old(:) > 0._rk .and. psi_new(:) < 0._rk)
        psi_new(:) = 0._rk
    end where

end subroutine update_psi

subroutine compute_water_balance_residuals(h_0, h_new, h_pond0, h_pond_new, h_inf_pot, h_e_pond, sink, &
                                         & q_face, layer_residual, total_residual                     )
    real(rk), intent(in) :: h_0(:), h_new(:), h_pond0, h_pond_new, h_inf_pot, h_e_pond
    real(rk), intent(in) :: sink(:), q_face(:)
    real(rk), intent(out) :: layer_residual(:), total_residual

    integer :: i, nly
    real(rk) :: soil_change, pond_change, sink_total, bottom_out

    nly = size(h_0)

    do i = 1, nly
        layer_residual(i) = (h_new(i) - h_0(i)) - (q_face(i) - q_face(i+1) - sink(i))
    end do

    soil_change = sum(h_new(:) - h_0(:))
    pond_change = h_pond_new - h_pond0
    sink_total = sum(sink(:)) + h_e_pond
    bottom_out = q_face(nly+1)

    total_residual = (soil_change + pond_change) - (h_inf_pot - sink_total - bottom_out)

end subroutine compute_water_balance_residuals

subroutine compute_modified_picard_balance_residuals(h_0, h_old, psi_old, psi_new, cap_h, &
                                                   & h_pond0, h_pond_new, h_inf_pot,       &
                                                   & h_e_pond, sink, q_face,               &
                                                   & storage_change, layer_residual,       &
                                                   & soil_change, total_residual)

    real(rk), intent(in) :: h_0(:), h_old(:), psi_old(:), psi_new(:), cap_h(:)
    real(rk), intent(in) :: h_pond0, h_pond_new, h_inf_pot, h_e_pond
    real(rk), intent(in) :: sink(:), q_face(:)
    real(rk), intent(out) :: storage_change(:), layer_residual(:)
    real(rk), intent(out) :: soil_change, total_residual

    integer :: i, nly
    real(rk) :: pond_change, sink_total, bottom_out

    nly = size(h_0)

    do i = 1, nly
        storage_change(i) = (h_old(i) - h_0(i)) + cap_h(i) * (psi_new(i) - psi_old(i))
        layer_residual(i) = storage_change(i) - (q_face(i) - q_face(i+1) - sink(i))
    end do

    soil_change = sum(storage_change(:))
    pond_change = h_pond_new - h_pond0
    sink_total = sum(sink(:)) + h_e_pond
    bottom_out = q_face(nly+1)

    total_residual = (soil_change + pond_change) - (h_inf_pot - sink_total - bottom_out)

end subroutine compute_modified_picard_balance_residuals

subroutine surface_boundary_terms(thickness_top, z_mid_top, psi_top, k_node_top, k_sat_top, &
                                & h_pond_mean, h_inf_pot, lambda_up, grav_up, q_top)
    real(rk), intent(in) :: thickness_top, z_mid_top, psi_top, k_node_top, k_sat_top
    real(rk), intent(in) :: h_pond_mean, h_inf_pot
    real(rk), intent(out) :: lambda_up ! Conductance from the surface into the top layer [/hr]. Represents how strongly infiltration depends on pressure gradient.
    real(rk), intent(out) :: grav_up   ! Represents the pressure-independent component of the surface inflow.
    real(rk), intent(out) :: q_top     ! Flux from the surface into the top layer [mm/hr]

    real(rk) :: dist_top, head_top, k_face, q_darcy, head_surface

    if (h_inf_pot <= 0._rk) return

    dist_top = 0.5_rk * thickness_top
    head_top = z_mid_top + psi_top
    head_surface = h_pond_mean

    ! Formally, we should set k_face = k_node_top, for consistency with other layers.
    ! However, that way infiltration is too low when the first layer is very dry, despite availability of incoming water.
    ! We can assume the wetting front uses a k value that is closer to saturation than the node's (layer midpoint) value.
    k_face = 0.5_rk * (k_sat_top + k_node_top)

    ! Darcy's law
    q_darcy = max(0._rk, k_face * (head_surface - head_top) / dist_top)

    if (q_darcy > h_inf_pot) then
        ! Supply-limited infiltration (typical scenario for rain/irrigation unless the top layer has very low k)
        q_top = h_inf_pot
        lambda_up = 0._rk ! Infiltration doesn't depend on pressure gradient at all; it becomes a fixed flux
        grav_up = h_inf_pot
    else
        ! Darcy-limited infiltration (common when ponding is abundant)
        q_top = q_darcy
        lambda_up = k_face / dist_top ! i.e. the opposite of the "resistance" term in Darcy's law
        grav_up = lambda_up * (head_surface - z_mid_top)
    end if
end subroutine surface_boundary_terms

! computes:
! - lambda_dn and grav_dn (used in richards assembly)
! - q_bot (used when calculating balance residuals)
! todo: since each caller only needs one of these outputs, consider splitting this into two separate subroutines.
subroutine bottom_boundary_terms(thickness_bot, z_mid_bot, psi_bot_node, k_node_bot, k_sat_bot, &
                               & use_head_bottom, z_wt, lambda_dn, grav_dn, q_bot)
    real(rk), intent(in) :: thickness_bot, z_mid_bot, psi_bot_node, k_node_bot, k_sat_bot, z_wt
    logical, intent(in) :: use_head_bottom
    real(rk), intent(out) :: lambda_dn, grav_dn
    real(rk), intent(out), optional :: q_bot

    real(rk) :: dist_bot, z_bot_face, psi_bot_face, head_bot, k_face_bot

    if (use_head_bottom) then
        ! When the prescribed water table is within the profile, apply the corresponding
        ! total head at the bottom face instead of connecting the last node directly to z_wt.
        z_bot_face = z_mid_bot - 0.5_rk * thickness_bot
        head_bot = z_wt
        psi_bot_face = head_bot - z_bot_face
        dist_bot = abs(z_mid_bot - z_bot_face)

        k_face_bot = interface_k(k_node_bot, k_sat_bot, 0.5_rk * thickness_bot, 0._rk, psi_bot_node, psi_bot_face)

        lambda_dn = k_face_bot / positive(dist_bot)
        grav_dn = lambda_dn * (z_mid_bot - head_bot)
    else
        ! Free drainage: assumes unitary gradient at the bottom boundary, making flow equal to the conductivity of the last node.
        ! Note: while allowing positive pressure to increase flow may sound reasonable, this is the most agnostic choice in terms of what lies below the profile
        !       (i.e., we assume the profile extends further down with the same properties (--> same pressure) as the last layer).
        !       Additionally, by not using a dist_bot term, we ensure behaviour is the same regardless of the last layer's thickness.
        lambda_dn = 0._rk
        grav_dn = k_node_bot
    end if

    if (present(q_bot)) then
        q_bot = grav_dn + lambda_dn * psi_bot_node
    end if
end subroutine bottom_boundary_terms

pure real(rk) function interface_k(k1, k2, d1, d2, psi1, psi2)
    real(rk), intent(in) :: k1, k2, d1, d2, psi1, psi2
    real(rk) :: w_sat

    ! Conductivities have a hard switch at psi = 0 (k stops increasing when psi >= 0).
    ! This can make the solver struggle to converge when a layer transitions between saturated and unsaturated states (fluxes through its faces might keep oscillating).
    ! Here, we...
    w_sat = sat_transition_weight(psi1) * sat_transition_weight(psi2)

!    interface_k = w_sat           * (d1 + d2) / (d1/k1 + d2/k2) + & !<-- harmonic mean (dominates when both layers are saturated)
!                & (1._rk - w_sat) * sqrt(k1*k2)                     !<-- geometric mean (dominates when both layers are dry)

    ! ONLY HARMONIC VERSION:
    interface_k = (d1 + d2) / (d1/k1 + d2/k2)
end function interface_k

! Depending on layer state, returns a weight of:
! 0 when unsaturated;
! 1 when saturated;
! between 0 and 1 when in a near-saturation band (-psi_face_blend < psi < psi_face_blend).
pure real(rk) function sat_transition_weight(psi)
    real(rk), intent(in) :: psi

    sat_transition_weight = min(1._rk, max(0._rk, 0.5_rk * (1._rk + psi / psi_face_blend)))
end function sat_transition_weight

end module mod_richards
