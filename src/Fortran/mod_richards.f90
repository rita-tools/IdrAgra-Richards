module mod_richards
use mod_settings, only: pars
use mod_databases, only: soil_db
use mod_utility, only: rk, positive
use mod_logger, only: loge, logw, logi
use mod_soil, only: get_vg_state, sat_dt_dpsi
use mod_timing, only: timer_start, timer_stop_add
implicit none
private
public :: build_hydraulic_state, build_soil_fluxes, assemble_linear_system, solve_richards, evaluate_current_state, &
        & damp_richards_solution, compute_layer_balance_residuals, update_psi, correct_dh_dpsi

real(rk), parameter :: omega_aitken_min = 0.05_rk ! [-] lower bound for adaptive damping seeds

contains

! For each layer, according to its pressure head, gets 1)water content, 2)total hydraulic head,
! 3)hydraulic conductivity, and 4)capacity (how much water content changes with pressure head).
! Conductivity and capacity are assumed constant (i.e., are "frozen") during each Picard iteration.
subroutine build_hydraulic_state(s_id, psi, thickness, k_sat, z_mid, h, head, k_act, dh_dpsi)
    integer, intent(in) :: s_id
    real(rk), intent(in) :: psi(:), thickness(:), k_sat(:), z_mid(:)
    real(rk), intent(out) :: h(:)      ! Water content per layer [mm]
    real(rk), intent(out) :: head(:)   ! Total hydraulic head at layer midpoints [mm] (i.e. pressure + elevation)
    real(rk), intent(out) :: k_act(:)  ! Actual hydraulic conductivity at layer midpoints [mm/hr]
    real(rk), intent(out) :: dh_dpsi(:)! Base dh/dpsi before pressurized drying correction [mm/mm]

    integer :: ly, nly
    real(rk) :: t, kr, dt_dpsi

    nly = size(psi)
    do ly = 1, nly

        ! Gets soil state for this layer at the current pressure head
        call get_vg_state(s_id, ly, psi(ly), t, kr, dt_dpsi)

        h(ly) = t * thickness(ly)
        k_act(ly) = k_sat(ly) * kr
        head(ly) = z_mid(ly) + psi(ly)
        dh_dpsi(ly) = thickness(ly) * dt_dpsi

    end do
end subroutine build_hydraulic_state

! Corrects the base dh_dpsi term (computed in build_hydraulic_state) for saturated layers that are trying to dry out.
! (we assume dh_dpsi doesn't change during the iteration, i.e. that the relationship between
!  storage and pressure head is linear. Otherwise we couldn't solve Richards' equation as a linear system!)
subroutine correct_dh_dpsi(s_id, psi, thickness, q_face, sink, dh_dpsi)
    integer, intent(in) :: s_id
    real(rk), intent(in) :: psi(:), thickness(:), q_face(:), sink(:)
    real(rk), intent(inout) :: dh_dpsi(:)

    integer :: ly, nly
    real(rk) :: net_layer_in

    nly = size(psi)
    do ly = 1, nly
        if (psi(ly) < 0._rk) cycle

        ! Pressurized case: 0 by default (h no longer changes with psi at saturation).
        dh_dpsi(ly) = 0._rk ! (should already be 0, this is just a safety check)

        ! Correction for layers that are saturated but are trying to dry out during this iteration
        net_layer_in = q_face(ly) - q_face(ly+1) - sink(ly)
        if (net_layer_in + pars%h_converg < 0._rk) then
            dh_dpsi(ly) = sat_dt_dpsi(s_id, ly) * thickness(ly)
        end if
    end do
end subroutine correct_dh_dpsi

! Calculates water exchanged through soil faces during the time-step (positive downwards)
subroutine build_soil_fluxes(dt_hr, thickness, z_mid, head, k_node, k_sat, h_pond_mean, h_inf_pot, has_wt_data, z_wt, q_face)

    real(rk), intent(in) :: dt_hr, thickness(:), z_mid(:), head(:), k_node(:), k_sat(:)
    real(rk), intent(in) :: h_pond_mean, h_inf_pot, z_wt
    logical, intent(in) :: has_wt_data
    real(rk), intent(out) :: q_face(:)

    integer :: ly, nly
    real(rk) :: delta_z, k_face, psi_bot
    real(rk) :: psi_top, lambda_up, lambda_dn, grav_up, grav_dn

    nly = size(head)

    ! q_face(1): top boundary into layer 1
    if (h_inf_pot > 0._rk) then
        psi_top = head(1) - z_mid(1)
        call surface_boundary_terms(thickness(1), z_mid(1), psi_top, k_node(1), k_sat(1), &
                                  & h_pond_mean, h_inf_pot, lambda_up, grav_up, q_face(1) )
        q_face(1) = q_face(1) * dt_hr
    else
        q_face(1) = 0._rk
    end if

    ! q_face(ly+1): from layer ly into layer ly+1
    do ly = 1, nly-1
        delta_z = abs(z_mid(ly) - z_mid(ly+1))
        k_face = interface_k(k_node(ly), k_node(ly+1), 0.5_rk*thickness(ly), 0.5_rk*thickness(ly+1))
        q_face(ly+1) = dt_hr * k_face * (head(ly) - head(ly+1)) / delta_z
    end do

    ! q_face(nly+1): from layer nly to bottom boundary (out of the profile)
    psi_bot = head(nly) - z_mid(nly)
    call bottom_boundary_terms(thickness(nly), z_mid(nly), psi_bot, k_node(nly), k_sat(nly), &
                             & has_wt_data, z_wt, lambda_dn, grav_dn, q_face(nly+1)          )
    q_face(nly+1) = q_face(nly+1) * dt_hr

end subroutine build_soil_fluxes

! We start from the idea that, for each layer i:
!   h_new(i) ≈ h(i) + dh_dpsi(i) * (psi_new(i) - psi(i))
! And that our water balance is:
!   h_new(i) = h_0(i) + dt * (q_up - q_dn) - sink(i)

! If we substitute h_new between these two equations, we can rearrange to get:
! dh_dpsi(i)*psi_new(i) = h_0(i) - h(i) + dh_dpsi(i)*psi(i) + dt * (q_up - q_dn) - sink(i)

! After substituting the expressions for q_up and q_dn, we get for each layer an equation of the form:
!     (-dt*lambda_up) * psi_new(i-1)
!   + (dh_dpsi(i) + dt*(lambda_up + lambda_dn)) * psi_new(i)
!   + (-dt*lambda_dn) * psi_new(i+1)
!   =
!   h_0(i) - h(i) + dh_dpsi(i)*psi(i) - sink(i) + dt*(grav_up - grav_dn)   [<--- known terms, i.e. the "right-hand side" (rhs)]

! or, more concisely:
!   a(i)*psi_new(i-1) + b(i)*psi_new(i) + c(i)*psi_new(i+1) = rhs(i)
! Here we create and solve the linear system made of these equations for all layers at once.
subroutine solve_richards(dt_hr, h_0, h, psi, thickness, z_mid, k, k_sat, dh_dpsi,     &
                        & h_pond_mean, h_inf_pot, has_wt_data, z_wt, sink, psi_richards)
    real(rk), intent(in) :: dt_hr, h_pond_mean, h_inf_pot, z_wt
    real(rk), intent(in) :: h_0(:), h(:), psi(:), thickness(:), z_mid(:)
    real(rk), intent(in) :: k(:), k_sat(:), dh_dpsi(:), sink(:)
    logical, intent(in) :: has_wt_data
    real(rk), intent(out) :: psi_richards(:)

    real(rk) :: a(size(h_0)), b(size(h_0)), c(size(h_0)), rhs(size(h_0))

    ! Obtains the a, b, c and rhs coefficients of the system
    call assemble_linear_system(dt_hr, h_0, h, psi, thickness, z_mid, k, k_sat, dh_dpsi,     &
                              & h_pond_mean, h_inf_pot, has_wt_data, z_wt, sink, a, b, c, rhs)

    ! Solves the system to get the new state
    call ensure_system_is_solvable(a, b, c, rhs, psi)
    call solve_tridiagonal_system(a, b, c, rhs, psi_richards)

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

subroutine assemble_linear_system(dt_hr, h_0, h, psi, thickness, z_mid, k, k_sat, dh_dpsi,    &
                                & h_pond_mean, h_inf_pot, has_wt_data, z_wt, sink, a, b, c, rhs)
    real(rk), intent(in) :: dt_hr, h_pond_mean, h_inf_pot, z_wt
    real(rk), intent(in) :: h_0(:), h(:), psi(:), thickness(:), z_mid(:), k(:), k_sat(:), dh_dpsi(:), sink(:)
    logical, intent(in) :: has_wt_data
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

        call bottom_boundary_terms(thickness(1), z_mid(1), psi(1), k(1), k_sat(1), has_wt_data, z_wt, lambda_dn, grav_dn)

        b(1) = dh_dpsi(1) + dt_hr * (lambda_up + lambda_dn)
        rhs(1) = h_0(1) - h(1) + dh_dpsi(1) * psi(1) - sink(1) + dt_hr * (grav_up - grav_dn)
        return
    end if

    ! top row (i.e. layer 1)
    delta_z_dn = abs(z_mid(1) - z_mid(2))
    lambda_dn = interface_k(k(1), k(2), 0.5_rk*thickness(1), 0.5_rk*thickness(2)) / delta_z_dn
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
    b(1) = dh_dpsi(1) + dt_hr * (lambda_up + lambda_dn)
    c(1) = -dt_hr * lambda_dn
    rhs(1) = h_0(1) - h(1) + dh_dpsi(1) * psi(1) - sink(1) + dt_hr * (grav_up - grav_dn)

    ! interior rows (i.e. layers 2 to nly-1)
    do i = 2, nly-1
        delta_z_up = abs(z_mid(i-1) - z_mid(i)  )
        delta_z_dn = abs(z_mid(i)   - z_mid(i+1))

        lambda_up = interface_k(k(i-1), k(i),   0.5_rk*thickness(i-1), 0.5_rk*thickness(i)  ) / delta_z_up
        lambda_dn = interface_k(k(i),   k(i+1), 0.5_rk*thickness(i),   0.5_rk*thickness(i+1)) / delta_z_dn

        grav_up = lambda_up * (z_mid(i-1) - z_mid(i))
        grav_dn = lambda_dn * (z_mid(i) - z_mid(i+1))

        a(i) = -dt_hr * lambda_up
        b(i) =  dh_dpsi(i) + dt_hr * (lambda_up + lambda_dn)
        c(i) = -dt_hr * lambda_dn
        rhs(i) = h_0(i) - h(i) + dh_dpsi(i) * psi(i) - sink(i) + dt_hr * (grav_up - grav_dn)
    end do

    ! bottom row (i.e. layer nly)
    delta_z_up = abs(z_mid(nly-1) - z_mid(nly))
    lambda_up = interface_k(k(nly-1), k(nly), 0.5_rk*thickness(nly-1), 0.5_rk*thickness(nly)) / delta_z_up
    grav_up = lambda_up * (z_mid(nly-1) - z_mid(nly))

    call bottom_boundary_terms(thickness(nly), z_mid(nly), psi(nly), k(nly), k_sat(nly), has_wt_data, z_wt, lambda_dn, grav_dn)

    a(nly) = -dt_hr * lambda_up
    b(nly) = dh_dpsi(nly) + dt_hr * (lambda_up + lambda_dn)
    c(nly) = 0._rk
    rhs(nly) = h_0(nly) - h(nly) + dh_dpsi(nly) * psi(nly) - sink(nly) + dt_hr * (grav_up - grav_dn)

end subroutine assemble_linear_system

subroutine solve_tridiagonal_system(a, b, c, rhs, x)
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
end subroutine solve_tridiagonal_system

! Judges how well the current soil state satisfies the time-step water balance
subroutine evaluate_current_state(dt_hr, h_0, h_state, thickness, z_mid, head_state, k_state, k_sat, h_pond0, &
                                & h_pond_mean, h_inf_pot, h_e_pond, q_top_supply, has_wt_data, z_wt, sink,    &
                                & q_face, global_residual, resid_tolerance, balance_residual_lyr              )

    real(rk), intent(in) :: dt_hr, h_pond0, h_pond_mean, h_inf_pot, h_e_pond, q_top_supply, z_wt
    real(rk), intent(in) :: h_0(:), h_state(:), thickness(:), z_mid(:), head_state(:), k_state(:), k_sat(:), sink(:)
    logical, intent(in) :: has_wt_data
    real(rk), intent(out) :: q_face(:)
    real(rk), intent(out) :: global_residual, resid_tolerance
    real(rk), intent(out), optional :: balance_residual_lyr(:)
    real(rk) :: h_pond_state, total_balance_residual

    call build_soil_fluxes(dt_hr, thickness, z_mid, head_state, k_state, k_sat, &
                         & h_pond_mean, q_top_supply, has_wt_data, z_wt, q_face )
    h_pond_state = max(0._rk, h_pond0 + h_inf_pot - h_e_pond - q_face(1))

    if (present(balance_residual_lyr)) then
        call compute_water_balance_residuals(h_0, h_state, h_pond0, h_pond_state, h_inf_pot, h_e_pond, sink,      &
                                           & q_face, balance_residual_lyr, total_balance_residual, global_residual)
    else
        global_residual = compute_global_residual(h_0, h_state, h_pond0, h_pond_state, h_inf_pot, h_e_pond, sink, q_face)
    end if
    resid_tolerance = 1.e-6_rk + 1.e-3_rk * max(global_residual, pars%h_converg)

end subroutine evaluate_current_state

! Decides whether to accept psi_richards entirely (omega = 1) or to blend it with psi_old (omega < 1)
subroutine damp_richards_solution(dt_hr, s_id, h_0, h_old, psi_old, thickness, z_mid, k_old, k_sat, h_pond0,              &
                                 & h_pond_mean, h_inf_pot, h_e_pond, q_top_supply, has_wt_data, z_wt,                     &
                                 & h_sink, psi_richards, prev_picard_correction, has_aitken_history, global_residual_old, &
                                 & resid_tol, psi_new, h_new, head_new, k_new, dh_dpsi_new, q_face_new,                   &
                                 & h_pond_new, balance_residual_lyr, omega_selected, ls_iter_selected,                    &
                                 & ls_attempts_used, no_acceptable_candidate, global_residual_new,                        &
                                 & max_dpsi_raw, max_dpsi_selected, time_update_psi_s, time_state_s,                      &
                                 & time_residual_s, time_best_copy_s                                                      )

    integer, intent(in) :: s_id
    real(rk), intent(in) :: h_0(:), h_old(:), psi_old(:), thickness(:), z_mid(:), k_old(:), k_sat(:)
    real(rk), intent(in) :: h_pond0, h_pond_mean, h_inf_pot, h_e_pond, q_top_supply, z_wt
    real(rk), intent(in) :: h_sink(:), psi_richards(:), global_residual_old, resid_tol, dt_hr
    logical, intent(in) :: has_wt_data
    logical, intent(inout) :: has_aitken_history
    real(rk), intent(inout) :: omega_selected
    real(rk), intent(out) :: psi_new(:), h_new(:), head_new(:), k_new(:), dh_dpsi_new(:), prev_picard_correction(:)
    real(rk), intent(out) :: q_face_new(:), h_pond_new, balance_residual_lyr(:)
    real(rk), intent(out) :: global_residual_new, max_dpsi_raw, max_dpsi_selected
    real(rk), intent(inout), optional :: time_update_psi_s, time_state_s, time_residual_s, time_best_copy_s
    integer, intent(out) :: ls_iter_selected, ls_attempts_used
    logical, intent(out) :: no_acceptable_candidate

    real(rk) :: psi_best(size(psi_old)), h_best(size(h_old)), head_best(size(h_old)), k_best(size(k_old))
    real(rk) :: dh_dpsi_best(size(dh_dpsi_new))
    real(rk) :: q_face_best(size(q_face_new)), balance_residual_best(size(balance_residual_lyr))
    real(rk) :: omega, omega_best, global_residual_best, resid_tol_new, h_pond_best
    real(rk) :: picard_correction(size(psi_old))
    integer(kind=8) :: timer_clock_start
    integer :: ls_iter, ls_iter_best
    logical :: accepted_step, is_best_candidate, is_acceptable

    accepted_step = .false.
    global_residual_best = huge(1._rk)
    omega_best = 0._rk
    ls_iter_best = 0
    ls_attempts_used = 0
    no_acceptable_candidate = .false.
    picard_correction(:) = psi_richards(:) - psi_old(:)
    max_dpsi_raw = maxval(abs(picard_correction(:)))

    ! If we have history from previous iterations, choose starting omega using Aitken's method;
    ! Else, use 1 for normal conditions or 0.5 for cases that are expected to be hard to solve (i.e. pressurized/ponded)
    call choose_starting_omega(h_pond_mean, h_inf_pot, psi_old, picard_correction,               &
                              & prev_picard_correction, omega_selected, has_aitken_history, omega)

    ! Line search: finds the new solution on the "line" between the old and richards-proposed state by trying different omega values.
    do ls_iter = 1, pars%max_line_search_attempts
        ls_attempts_used = ls_iter

        ! Blends psi_old and psi_richards (according to omega) to get psi_new; then evaluates the new state
        if (present(time_update_psi_s)) call timer_start(timer_clock_start)
        call update_psi(psi_old, psi_richards, omega, psi_new)
        if (present(time_update_psi_s)) call timer_stop_add(timer_clock_start, time_update_psi_s)

        if (present(time_state_s)) call timer_start(timer_clock_start)
        call build_hydraulic_state(s_id, psi_new, thickness, k_sat, z_mid, h_new, head_new, k_new, dh_dpsi_new)
        if (present(time_state_s)) call timer_stop_add(timer_clock_start, time_state_s)

        if (present(time_residual_s)) call timer_start(timer_clock_start)
        call evaluate_current_state(dt_hr, h_0, h_new, thickness, z_mid, head_new, k_new, k_sat, h_pond0,      &
                                  & h_pond_mean, h_inf_pot, h_e_pond, q_top_supply, has_wt_data, z_wt, h_sink, &
                                  & q_face_new, global_residual_new, resid_tol_new, balance_residual_lyr       )
        h_pond_new = max(0._rk, h_pond0 + h_inf_pot - h_e_pond - q_face_new(1))
        if (present(time_residual_s)) call timer_stop_add(timer_clock_start, time_residual_s)

        is_best_candidate = (global_residual_new < global_residual_best)
        is_acceptable = (global_residual_new <= global_residual_old + resid_tol)

        ! Solver is progressing towards a solution (not necessarily stable yet, but better than last Picard iteration)
        ! (i.e. found a _new state that is better than the starting _old one; goes back to the main loop and uses it as the starting point for the next iteration)
        if (is_acceptable) then
            accepted_step = .true.
            omega_selected = omega
            ls_iter_selected = ls_iter
            exit
        end if

        if (is_best_candidate) then
            if (present(time_best_copy_s)) call timer_start(timer_clock_start)
            global_residual_best     = global_residual_new
            omega_best               = omega
            ls_iter_best             = ls_iter
            psi_best(:)              = psi_new(:)
            h_best(:)                = h_new(:)
            head_best(:)             = head_new(:)
            k_best(:)                = k_new(:)
            dh_dpsi_best(:)          = dh_dpsi_new(:)
            q_face_best(:)           = q_face_new(:)
            h_pond_best              = h_pond_new
            balance_residual_best(:) = balance_residual_lyr(:)
            if (present(time_best_copy_s)) call timer_stop_add(timer_clock_start, time_best_copy_s)
        end if

        ! Solution wasn't acceptable; retries with a lower omega (i.e. more damping, closer to old state)
        omega = 0.5_rk * omega
    end do

    ! No solution was better than last iteration (i.e. new state isn't better than old); chooses the "least bad" solution
    if (.not. accepted_step) then
        no_acceptable_candidate = .true.
        if (ls_iter_best > 0) then
            psi_new(:)              = psi_best(:)
            h_new(:)                = h_best(:)
            head_new(:)             = head_best(:)
            k_new(:)                = k_best(:)
            dh_dpsi_new(:)          = dh_dpsi_best(:)
            q_face_new(:)           = q_face_best(:)
            h_pond_new              = h_pond_best
            balance_residual_lyr(:) = balance_residual_best(:)
            omega_selected          = omega_best
            ls_iter_selected        = ls_iter_best
            global_residual_new     = global_residual_best
        else
            ! Defensive fallback for the rare case every trial residual is non-finite.
            psi_new(:)              = psi_old(:)
            h_new(:)                = h_old(:)
            head_new(:)             = z_mid(:) + psi_old(:)
            k_new(:)                = k_old(:)
            dh_dpsi_new(:)          = 0._rk
            q_face_new(:)           = 0._rk
            h_pond_new              = max(0._rk, h_pond0 + h_inf_pot - h_e_pond)
            balance_residual_lyr(:) = 0._rk
            omega_selected          = 0._rk
            ls_iter_selected        = 0
            global_residual_new     = global_residual_best
        end if
    end if

    max_dpsi_selected = maxval(abs(psi_new(:) - psi_old(:)))
    prev_picard_correction(:) = picard_correction(:)
    has_aitken_history = .true.

end subroutine damp_richards_solution

subroutine update_psi(psi_old, psi_richards, omega, psi_new)
    real(rk), intent(in) :: psi_old(:), psi_richards(:), omega
    real(rk), intent(out) :: psi_new(:)

    psi_new(:) = psi_old(:) + omega * (psi_richards(:) - psi_old(:))

    ! A pressurized layer can't dry out in a single iteration; instead, it reaches psi = 0 and waits the next iteration to dry further.
    ! This is more numerically stable than allowing psi to jump directly from positive to negative values.
    where (psi_old(:) > 0._rk .and. psi_new(:) < 0._rk)
        psi_new(:) = 0._rk
    end where

end subroutine update_psi

subroutine choose_starting_omega(h_pond_mean, h_inf_pot, psi_old, picard_correction,          &
                               & prev_picard_correction, prev_omega, has_aitken_history, omega)
    real(rk), intent(in) :: h_pond_mean, h_inf_pot, psi_old(:), picard_correction(:), prev_picard_correction(:), prev_omega
    logical, intent(in) :: has_aitken_history
    real(rk), intent(out) :: omega

    if (has_aitken_history) then
        omega = aitken_relaxation_seed(prev_picard_correction, picard_correction, prev_omega, 0.5_rk)
    else if (h_pond_mean <= 0._rk .and. h_inf_pot <= 0._rk .and. maxval(psi_old(:)) <= 0._rk) then
        omega = 1._rk
    else
        omega = 0.5_rk
    end if
end subroutine choose_starting_omega

real(rk) function aitken_relaxation_seed(prev_picard_correction, picard_correction, prev_omega, omega_fallback)
    real(rk), intent(in) :: prev_picard_correction(:), picard_correction(:), prev_omega, omega_fallback

    integer :: i
    real(rk) :: correction_delta, denom, numer, omega_candidate

    aitken_relaxation_seed = omega_fallback
    if (prev_omega <= 0._rk) return

    denom = 0._rk
    numer = 0._rk
    do i = 1, size(picard_correction)
        correction_delta = picard_correction(i) - prev_picard_correction(i)
        denom = denom + correction_delta * correction_delta
        numer = numer + prev_picard_correction(i) * correction_delta
    end do
    if (denom <= tiny(1._rk)) return

    omega_candidate = -prev_omega * numer / denom
    if (omega_candidate /= omega_candidate) return

    ! Dynamic Aitken relaxation updates only the scalar damping factor while
    ! keeping the Picard/Richards search direction unchanged.
    aitken_relaxation_seed = min(1._rk, max(omega_aitken_min, omega_candidate))
end function aitken_relaxation_seed

subroutine compute_layer_balance_residuals(h_0, h_new, sink, q_face, layer_residual)
    real(rk), intent(in) :: h_0(:), h_new(:), sink(:), q_face(:)
    real(rk), intent(out) :: layer_residual(:)

    integer :: i

    do i = 1, size(h_0)
        layer_residual(i) = (h_new(i) - h_0(i)) - (q_face(i) - q_face(i+1) - sink(i))
    end do

end subroutine compute_layer_balance_residuals

real(rk) function compute_global_residual(h_0, h_new, h_pond0, h_pond_new, h_inf_pot, h_e_pond, sink, q_face)
    real(rk), intent(in) :: h_0(:), h_new(:), h_pond0, h_pond_new, h_inf_pot, h_e_pond
    real(rk), intent(in) :: sink(:), q_face(:)

    real(rk) :: total_residual

    total_residual = (sum(h_new(:) - h_0(:)) + h_pond_new - h_pond0) - &
                   & (h_inf_pot - (sum(sink(:)) + h_e_pond) - q_face(size(h_0) + 1))
    compute_global_residual = abs(total_residual)
end function compute_global_residual

subroutine compute_water_balance_residuals(h_0, h_new, h_pond0, h_pond_new, h_inf_pot, h_e_pond, sink, &
                                         & q_face, layer_residual, total_residual, global_residual     )
    real(rk), intent(in) :: h_0(:), h_new(:), h_pond0, h_pond_new, h_inf_pot, h_e_pond
    real(rk), intent(in) :: sink(:), q_face(:)
    real(rk), intent(out) :: layer_residual(:), total_residual, global_residual

    integer :: nly
    nly = size(h_0)

    call compute_layer_balance_residuals(h_0, h_new, sink, q_face, layer_residual)
    total_residual = (sum(h_new(:) - h_0(:)) + h_pond_new - h_pond0) - &
                   & (h_inf_pot - (sum(sink(:)) + h_e_pond) - q_face(nly+1))
    global_residual = max(maxval(abs(layer_residual)), abs(total_residual))

end subroutine compute_water_balance_residuals

subroutine surface_boundary_terms(thickness_top, z_mid_top, psi_top, k_node_top, k_sat_top, &
                                & h_pond_mean, h_inf_pot, lambda_up, grav_up, q_top         )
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

    ! We assume that the wetting front uses a k value that is closer to saturation than the node's (layer midpoint) value.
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
! - q_bot (used when calculating balance residuals) (is negative for upward flow, which can happen in the wt branch)
subroutine bottom_boundary_terms(thickness_bot, z_mid_bot, psi_bot_node, k_node_bot, k_sat_bot, &
                               & has_wt_data, z_wt, lambda_dn, grav_dn, q_bot                   )
    real(rk), intent(in) :: thickness_bot, z_mid_bot, psi_bot_node, k_node_bot, k_sat_bot, z_wt
    logical, intent(in) :: has_wt_data
    real(rk), intent(out) :: lambda_dn, grav_dn
    real(rk), intent(out), optional :: q_bot
    real(rk) :: dist_bot, head_bot, k, delta_head
    logical :: wt_is_in_profile

    if (has_wt_data) then
        ! Couples the bottom node to a prescribed water table head through a vertical resistance.
        ! This is a Cauchy-like system in which aquifer resistances are ignored;
        ! we only consider the resistance of soil between the last node and the water table,
        ! assuming that the material below the profile has the same hydraulic behaviour as the last layer.

        head_bot = z_wt
        delta_head = z_mid_bot + psi_bot_node - head_bot
        dist_bot = max(0.5_rk * thickness_bot, z_mid_bot - z_wt) ! distance between last layer's midpoint and water table.
                                                                 ! a shallow wt is artificially "stopped" at the profile bottom, keeping resistance reasonable;
                                                                 ! the high wt pressure is still felt by the system, hindering downward flow according to delta_head.
        wt_is_in_profile = (z_wt > z_mid_bot - 0.5_rk * thickness_bot)
        if (wt_is_in_profile .and. delta_head < 0._rk) then
            k = bottom_wetting_k(k_node_bot, k_sat_bot, delta_head) ! If water table is in-profile and trying to wet the bottom layer (upward flow),
        else                                                        ! uses a conductivity that is closer to saturation (like we do for infiltration).
            k = k_node_bot ! normal conductivity
        end if

        lambda_dn = k / positive(dist_bot)
        grav_dn = lambda_dn * (z_mid_bot - head_bot)
        ! i.e. q_bot = delta_head / resistance   (where resistance = dist_bot / k)
    else
        ! Free drainage: assumes unitary gradient at the bottom boundary, making flow equal to the conductivity of the last node.
        ! This is analogous to SWAP's "SWBOTB = 7" option.
        ! Note: while allowing positive pressure to increase flow may sound reasonable, this is the most agnostic choice in terms of what lies below the profile
        !       (i.e., we assume the profile extends further down with the same properties (--> same pressure) as the last layer).
        !       Additionally, by not using a dist_bot term, we ensure behaviour is the same regardless of the last layer's thickness.

        lambda_dn = 0._rk
        grav_dn = k_node_bot
        ! i.e. q_bot = k_node_bot
    end if

    if (present(q_bot)) then
        q_bot = grav_dn + lambda_dn * psi_bot_node
    end if
end subroutine bottom_boundary_terms

! Computes 0.5*(k_node_bot + k_sat_bot), but makes sure the switch coming from normal behaviour isn't too abrupt (otherwise could cause convergence issues)
pure real(rk) function bottom_wetting_k(k_node_bot, k_sat_bot, delta_head)
    real(rk), intent(in) :: k_node_bot, k_sat_bot, delta_head
    real(rk), parameter :: transition_head = 10._rk ! [mm] pressure-head band used to avoid an abrupt k jump near zero gradient
    real(rk) :: wetting_weight

    wetting_weight = min(1._rk, -delta_head / transition_head) ! = 1 if delta_head <= -transition_head, i.e. gradient is clearly negative
    bottom_wetting_k = k_node_bot + wetting_weight * (0.5_rk * (k_node_bot + k_sat_bot) - k_node_bot) ! Reduces to 0.5*(k_node_bot + k_sat_bot) if wetting_weight = 1
end function bottom_wetting_k

! Calculates the conductivity through the face as the weighted arithmetic mean of the node conductivities.
! Harmonic and geometric means are also common choices for face conductivities; there isn't widespread consensus on the "best" one.
! Arithmetic mean seems the most fitting option in IdrAgra due to the usually rough profile discretization (harmonic simulates wetting of thick low-k layers too slowly).
pure real(rk) function interface_k(k1, k2, d1, d2)
    real(rk), intent(in) :: k1, k2, d1, d2
    interface_k = (d1 * k1 + d2 * k2) / (d1 + d2)

    ! test version: use weighted harmonic mean instead
    !interface_k = (d1 + d2) / (d1/k1 + d2/k2)

    ! test version: use geometric mean instead
    !interface_k = sqrt(k1 * k2)
end function interface_k

end module mod_richards
