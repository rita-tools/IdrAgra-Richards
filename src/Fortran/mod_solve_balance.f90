module mod_solve_balance
use mod_databases, only: soil_db, crop_db, irr_db, van_genuchten_params
use mod_soil, only: soil_layer_status, lyr_depth_mm, initialize_pressure_head_from_storage
use mod_settings, only: pars, arg, opts, is_control_cell, smart_refine_enabled
use mod_utility, only: rk, positive, no_value, itop, ftop, proportion, pause_and_stop
use mod_logger, only: loge, logw, logi
use mod_et, only: distribute_et, evaporate, get_wet_fraction, &
                & get_exposed_fraction, adjust_p, get_kc_max, calculate_stress
use mod_runoff, only: get_cn, get_runoff, calc_interception
use mod_percolation, only: build_hydraulic_state_from_psi, build_face_fluxes_from_state, solve_richards_picard_step, &
                          compute_water_balance_residuals, compute_modified_picard_balance_residuals,               &
                          capillary_rise, distribute_cap_rise, apply_picard_update,                                 &
                          apply_saturated_drainage_linearization
use mod_spacetime, only: to_hourly_et0, to_hourly_rain
use mod_output, only: print_iterations_log, print_balance_diagnostics, print_failure_tracker
use mod_decision_tables, only: consult_decision_table
implicit none
private
public :: solve_cell_balance

contains

! solves soil balance for a single cell in a single day
subroutine solve_cell_balance(h_rain, h_et0, dlh,                        &!<--weather
                            & c_id, kc_b, lai, cn_pheno, root_z,         &!<--crop
                            & s_id, h_pond, fw, fe, lyr,                 &!<--soil
                            & h_e_24, h_inf_24, h_runoff, h_intercept_day, &!<--fluxes (actually some other fluxes are in "lyr" todo: eventually clean up)
                            & slope, irr_method, cell_area, wtable_z,    &!<--cell info
                            & h_irr, date, cell, kc_max, p_raw, dtbl_args)!<--other

    character(len=10), intent(in) :: date
    real(rk), intent(in) :: h_rain, h_et0, kc_b, lai, slope, cn_pheno, kc_max, fe, dtbl_args(:), cell_area, root_z, wtable_z, dlh
    integer, intent(in) :: c_id, s_id, irr_method, cell
    real(rk), intent(inout) :: h_pond, fw, p_raw, h_irr
    type(soil_layer_status), intent(inout) :: lyr(:)
    real(rk), dimension(24), intent(inout) :: h_inf_24, h_e_24
    real(rk), intent(out) :: h_runoff, h_intercept_day

    real(rk), dimension(24) :: h_et0_24, h_irr_24, h_rain_24
    integer :: hr
    real(rk) :: cn, h_intercept, few, h_rain_net, h_irr_net, h_surf_drain, h_cap_rise
    real(rk) :: h_rain_ground, h_irr_above, h_irr_ground
    logical :: is_a_dry_but_closed_paddy

    ! ########## Daily part ##########

    ! if fw might have changed since yesterday (i.e. drip irrigated cell), update it along with p_raw
    ! (p_raw was obtained in calc_daily_irrigation() using fw from yesterday)
    if (fw < 1._rk .or. irr_db(irr_method)%fw < 1._rk) then
        fw = get_wet_fraction(fw, h_pond, h_rain, h_irr, irr_method)
        p_raw = adjust_p(h_et0, kc_max, kc_b, c_id, min(fw, fe))
    end if
    few = min(fe, fw) ! FAO56 eq. 75

    ! Calculates interception of rain and/or irrigation (if above canopy)
    ! Keeps the two fluxes separate to be able to deal with them differently later on (e.g. runoff calculation, spread to hourly values...)
    if (irr_db(irr_method)%above_canopy) then
        h_irr_above = h_irr; h_irr_ground = 0._rk
    else
        h_irr_above = 0._rk; h_irr_ground = h_irr
    end if
    h_intercept = calc_interception(h_rain + h_irr_above, lai, c_id)
    h_intercept_day = h_intercept
    h_rain_ground = h_rain - h_intercept * proportion(h_rain, h_irr)
    h_irr_ground = merge(h_irr_above - h_intercept * proportion(h_irr_above, h_rain), h_irr_ground, h_irr_ground==0._rk)

    ! drains ponding (partially or completely) in 2 scenarios:
    !   1. the decision table requested it (i.e. farmer action)
    !   2. the pond exceeds a maximum height (e.g. 20 mm)(max is reduced according to slope)
    if (h_pond > 0) then
        call drain_pond(slope, cell_area, h_pond, h_surf_drain,                              &!<--actual input/outputs
                       & dtbl_args, cell, date, c_id, s_id, irr_method, lyr(:)%et_frac, p_raw)!<--needed for consult_decision_table()
    else
        h_surf_drain = 0._rk
    end if

    ! Calculates runoff from rain and/or irrigation*
    is_a_dry_but_closed_paddy = .false. ! future: implement this logic (how? needs a lot of info that we don't track). Most commonly, it can happen in the case of AWD.
    if (h_pond > 0._rk .or. is_a_dry_but_closed_paddy) then
        h_runoff = 0._rk ! no runoff when there is ponding already
    else
        cn = get_cn(s_id, c_id, slope, lyr(1)%h, cn_pheno)
        h_runoff = get_runoff(cn, h_rain_ground) ! *Currently, runoff is not calculated for below-canopy irrigation, for consistency with v2.
                                                 ! The logic is that the farmer would not irrigate in a way that causes runoff.
                                                 ! todo: implement in a way that is reasonable (e.g. only for flood irrigation?)
    end if
    h_rain_net = h_rain_ground - h_runoff * proportion(h_rain_ground, h_irr_ground)
    h_irr_net = h_irr_ground - h_runoff * proportion(h_irr_ground, h_rain_ground)

    h_runoff = h_runoff + h_surf_drain ! only adds drained water to runoff after calculating infiltration
                                       ! (the drainage is assumed to happen right at the start of the day; after draining, rain/irrigation can infiltrate/runoff as usual)
                                       ! future: this kinda works for rice paddies, but maybe not for a very steep slope with fast drainage, where an hourly approach would be better

    ! Spreads daily values into hourly ones
    h_irr_24 = h_irr_net * irr_db(irr_method)%irr_hours
    h_rain_24 = to_hourly_rain(h_rain_net)
    h_et0_24 = to_hourly_et0(h_et0, dlh)

    ! ########## Hourly part ##########

    hour_by_hour: do hr = 1, 24

        if (opts%cap_rise_is_enabled) then
            h_cap_rise = capillary_rise(root_z, wtable_z, h_et0_24(hr), h_et0_24(hr)*kc_b, &
                                       & lyr(:), soil_db(s_id)%liu, cell, s_id, date, hr   )
            call distribute_cap_rise(h_cap_rise, root_z, s_id, hr, lyr(:))
        else
            lyr(:)%h_capil_24(hr) = 0._rk
        end if

        call solve_profile_balance(date, hr, cell, s_id,                         &
                                        h_rain_24(hr) + h_irr_24(hr), h_et0_24(hr),     &
                                        kc_b, kc_max, p_raw, few, wtable_z,             &    
                                        h_pond, lyr(:),                                 &
                                        h_e_24(hr), h_inf_24(hr)                        )

    end do hour_by_hour

end subroutine solve_cell_balance

subroutine solve_profile_balance(date, hr, cell, s_id,                          &
                                       & h_surf_net, h_et0,                     &
                                       & kc_b, kc_max, p_raw, few, wtable_z,    &
                                       & h_pond, lyr,                           &
                                       & h_e, h_inf)

    character(len=10), intent(in) :: date
    integer, intent(in) :: hr, cell, s_id
    real(rk), intent(in) :: h_surf_net, h_et0, kc_b, kc_max, p_raw, few, wtable_z
    real(rk), intent(inout) :: h_pond
    type(soil_layer_status), intent(inout) :: lyr(:)
    real(rk), intent(out) :: h_e, h_inf

    integer :: hr_fracs, next_hr_fracs, step, step_suggested_hr_fracs
    logical :: is_stable, stable_all, unstable_flag
    real(rk) :: dt_hr
    real(rk) :: h_backup(size(lyr)), psi_backup(size(lyr)), pond_backup

    ! backups (restore when retrying with finer fr)
    h_backup(:)   = lyr(:)%h
    psi_backup(:) = lyr(:)%psi
    pond_backup   = h_pond

    ! hour outputs
    lyr(:)%h_t_24(hr)    = 0._rk
    lyr(:)%h_perc_24(hr) = 0._rk
    h_e   = 0._rk
    h_inf = 0._rk

    unstable_flag = .false.

    hr_fracs = 1
    try_fr: do while (hr_fracs <= pars%max_hr_frac)

        ! restore start-of-hour state for this attempt
        lyr(:)%h   = h_backup(:)
        lyr(:)%psi = psi_backup(:)
        h_pond      = pond_backup

        lyr(:)%h_t_24(hr)    = 0._rk
        lyr(:)%h_perc_24(hr) = 0._rk
        h_e   = 0._rk
        h_inf = 0._rk

        dt_hr = 1._rk / real(hr_fracs, rk)
        stable_all = .true.
        next_hr_fracs = hr_fracs + 1

        do step = 1, hr_fracs
            call iterate_profile_balance(hr, step, dt_hr,                        &
                                       & h_surf_net*dt_hr, h_et0*dt_hr,         &
                                       & s_id, date, cell, kc_b, kc_max,        &
                                       & p_raw, few, wtable_z, h_pond,          &
                                       & lyr(:), h_e, h_inf, is_stable,         &
                                       & hr_fracs, step_suggested_hr_fracs,     &
                                       & hr_fracs == pars%max_hr_frac)

            if (.not. is_stable) then
                if (hr_fracs < pars%max_hr_frac) then
                    next_hr_fracs = max(next_hr_fracs, step_suggested_hr_fracs)
                    stable_all = .false.
                    hr_fracs = min(pars%max_hr_frac, next_hr_fracs)
                    cycle try_fr
                else
                    unstable_flag = .true.
                end if
            end if
        end do

        if (stable_all) exit try_fr
        hr_fracs = next_hr_fracs
    end do try_fr

    if (unstable_flag) then
        call logw("soil moisture didn't reach stable state after"//itop(pars%n_iterations)//"iterations performed at a"//&
                 &ftop(60._rk/real(pars%max_hr_frac,rk))//"minutes time-step.", date, cell, hour=hr)
    end if

end subroutine solve_profile_balance

subroutine iterate_profile_balance(hr, step, dt_hr, h_surf_net, h_et0,         &
                                 & s_id, date, cell, kc_b, kc_max, p_raw, few, &
                                 & wtable_z, h_pond, lyr,                       &
                                 & h_e_hour, h_inf_hour, is_stable, hr_fracs,   &
                                 & suggested_hr_fracs, track_failure)

    integer, intent(in) :: hr, step, s_id, cell, hr_fracs
    real(rk), intent(in) :: dt_hr, h_surf_net, h_et0, kc_b, kc_max, p_raw, few, wtable_z
    character(len=10), intent(in) :: date
    real(rk), intent(inout) :: h_pond
    type(soil_layer_status), intent(inout) :: lyr(:)
    real(rk), intent(inout) :: h_e_hour, h_inf_hour
    logical, intent(out) :: is_stable
    integer, intent(out) :: suggested_hr_fracs
    logical, intent(in) :: track_failure

    integer :: i, iteration, iter_last, nly
    real(rk) :: wtable_mm, z_wt, z_bot_face
    real(rk) :: h_e_pond, h_e_soil, h_e_soil_used, k_stress
    real(rk) :: diff_h, diff_p, diff_q, diff_b
    logical :: use_head_bottom

    real(rk) :: thickness(size(lyr)), h_sat(size(lyr)), h_res(size(lyr)), k_sat(size(lyr))
    real(rk) :: top_mm(size(lyr)), bot_mm(size(lyr)), z_mid(size(lyr))

    real(rk) :: h0(size(lyr)), h_old(size(lyr)), h_new(size(lyr))
    real(rk) :: psi_old(size(lyr)), psi_new(size(lyr)), psi_fix(size(lyr))
    real(rk) :: head_iter(size(lyr)), head_new(size(lyr))
    real(rk) :: k_old(size(lyr)), k_new(size(lyr))
    real(rk) :: cap_old(size(lyr)), cap_new(size(lyr))
    real(rk) :: h_iter(size(lyr)), h_t_pot(size(lyr)), h_t(size(lyr))
    real(rk) :: h_source(size(lyr)), h_sink(size(lyr))
    real(rk) :: psi_trial(size(lyr)), psi_best(size(lyr))
    real(rk) :: h_best(size(lyr)), head_best(size(lyr))
    real(rk) :: k_best(size(lyr)), cap_best(size(lyr))
    real(rk) :: q_face_rate_new(size(lyr)+1), q_face_step_new(size(lyr)+1)
    real(rk) :: q_face_step_old(size(lyr)+1)
    real(rk) :: q_face_rate_iter(size(lyr)+1), q_face_step_iter(size(lyr)+1)
    real(rk) :: diff_h_lyr(size(lyr)), diff_q_lyr(size(lyr))
    real(rk) :: balance_residual_lyr(size(lyr)), total_balance_residual
    real(rk) :: storage_change_picard(size(lyr)), balance_residual_picard_lyr(size(lyr))
    real(rk) :: soil_change_picard, total_balance_residual_picard
    real(rk) :: balance_residual_iter(size(lyr)), total_balance_residual_iter
    real(rk) :: current_balance_norm, candidate_balance_norm, best_balance_norm
    real(rk) :: resid_tol, omega_max, omega_try
    real(rk) :: prev_diff_b
    real(rk) :: h_pond_iter, h_pond_best
    integer :: ls_iter
    logical :: accepted_step
    logical :: should_refine_early
    real(rk), allocatable :: dbg_h_new(:,:), dbg_h_old(:,:), dbg_q_perc(:,:)
    real(rk), allocatable :: dbg_h_t(:,:)
    real(rk), allocatable :: dbg_storage(:,:), dbg_storage_picard(:,:)
    real(rk), allocatable :: dbg_face_in(:,:), dbg_face_out(:,:)
    real(rk), allocatable :: dbg_source(:,:), dbg_sink(:,:)
    real(rk), allocatable :: dbg_layer_res(:,:), dbg_layer_res_picard(:,:)
    real(rk), allocatable :: dbg_h_e(:), dbg_h_inf(:), dbg_h_rain(:)
    real(rk), allocatable :: dbg_soil_change(:), dbg_soil_change_picard(:)
    real(rk), allocatable :: dbg_pond_change(:), dbg_surface_in(:)
    real(rk), allocatable :: dbg_pond_evap(:), dbg_soil_evap(:)
    real(rk), allocatable :: dbg_bottom_flux(:)
    real(rk), allocatable :: dbg_total_res(:), dbg_total_res_picard(:)
    integer, allocatable :: dbg_iter(:)
    integer :: dbg_nsamp, dbg_maxsamp
    logical :: dbg_should_sample

    real(rk) :: h_pond0, h_pond_sub0, h_pond_old, h_pond_new, h_pond_mean
    real(rk) :: pond_time_frac, h_pond_after_evap
    logical :: is_below_res(size(lyr))

    nly = size(lyr)
    wtable_mm = wtable_z * 1000._rk
    z_wt = -wtable_mm

    ! precompute geometry and bounds
    do i = 1, nly
        thickness(i) = soil_db(s_id)%thickness(i)
        h_sat(i) = soil_db(s_id)%t_sat(i) * thickness(i)
        h_res(i) = soil_db(s_id)%t_res(i) * thickness(i)
        k_sat(i) = soil_db(s_id)%k_sat(i)

        top_mm(i) = lyr_depth_mm(s_id, i, "top")
        bot_mm(i) = lyr_depth_mm(s_id, i, "bottom")
        z_mid(i)  = -0.5_rk * (top_mm(i) + bot_mm(i))
    end do

    z_bot_face = -bot_mm(nly)
    use_head_bottom = (z_wt >= z_bot_face)

    ! Initializes iteration variables
    h0(:)      = lyr(:)%h
    h_old(:)   = lyr(:)%h
    psi_old(:) = lyr(:)%psi

    h_pond0     = h_pond
    h_pond_sub0 = max(0._rk, h_pond0 + h_surf_net)
    h_pond_old  = h_pond_sub0
    h_pond_mean = h_pond_sub0

    h_source(:) = lyr(:)%h_capil_24(hr) * dt_hr
    q_face_step_old(:) = 0._rk

    is_stable = .false.
    suggested_hr_fracs = max(1, hr_fracs)
    iter_last = 0
    dbg_maxsamp = 2 + max(pars%n_iterations, 1) / 5
    dbg_nsamp = 0
    prev_diff_b = huge(1._rk)

    allocate(dbg_h_new(nly, dbg_maxsamp), dbg_h_old(nly, dbg_maxsamp))
    allocate(dbg_q_perc(nly, dbg_maxsamp))
    allocate(dbg_h_t(nly, dbg_maxsamp), dbg_storage(nly, dbg_maxsamp))
    allocate(dbg_storage_picard(nly, dbg_maxsamp), dbg_face_in(nly, dbg_maxsamp))
    allocate(dbg_face_out(nly, dbg_maxsamp), dbg_source(nly, dbg_maxsamp))
    allocate(dbg_sink(nly, dbg_maxsamp))
    allocate(dbg_layer_res(nly, dbg_maxsamp), dbg_layer_res_picard(nly, dbg_maxsamp))
    allocate(dbg_h_e(dbg_maxsamp), dbg_h_inf(dbg_maxsamp), dbg_h_rain(dbg_maxsamp))
    allocate(dbg_soil_change(dbg_maxsamp), dbg_soil_change_picard(dbg_maxsamp))
    allocate(dbg_pond_change(dbg_maxsamp), dbg_surface_in(dbg_maxsamp))
    allocate(dbg_pond_evap(dbg_maxsamp), dbg_soil_evap(dbg_maxsamp))
    allocate(dbg_bottom_flux(dbg_maxsamp))
    allocate(dbg_total_res(dbg_maxsamp), dbg_total_res_picard(dbg_maxsamp))
    allocate(dbg_iter(dbg_maxsamp))

    do iteration = 1, max(pars%n_iterations, 1)
        iter_last = iteration

        ! ---------------- Current hydraulic state from psi ----------------

        call build_hydraulic_state_from_psi(s_id, psi_old, thickness, k_sat, z_mid, &
                                          & h_iter, head_iter, k_old, cap_old)

        ! ---------------- Evaporation ----------------

        call update_pond_evap(h_pond_sub0, h_pond_mean, h_et0, kc_b, kc_max, few, &
                            & h_e_pond, h_pond_after_evap, pond_time_frac)

        h_e_soil = (1._rk - pond_time_frac) * evaporate(kc_b, h0(1), few, s_id, kc_max, h_et0)

        ! ---------------- Transpiration ----------------

        do i = 1, nly
            if (lyr(i)%k_expl > 0._rk) then
                k_stress = calculate_stress(h0(i), lyr(i)%k_expl, s_id, i, p_raw)
                h_t_pot(i) = h_et0 * lyr(i)%et_frac * k_stress * kc_b
            else
                h_t_pot(i) = 0._rk
            end if
        end do

        call limit_layer_sinks(h0, h_res, h_source, h_t_pot, h_e_soil, h_t, h_e_soil_used, h_sink)

        ! ---------------- Current residual before Picard update ----------------

        call build_face_fluxes_from_state(thickness, z_mid, head_iter, k_old, k_sat,   &
                                        & h_pond_mean, h_pond_after_evap / dt_hr,       &
                                        & use_head_bottom, z_wt, q_face_rate_iter)

        q_face_step_iter(:) = q_face_rate_iter(:) * dt_hr
        q_face_step_iter(1) = max(0._rk, q_face_step_iter(1))
        h_pond_iter = max(0._rk, h_pond_sub0 - h_e_pond - q_face_step_iter(1))

        call apply_saturated_drainage_linearization(s_id, psi_old, thickness, q_face_step_iter, &
                                                  & h_source, h_sink, cap_old)

        call compute_water_balance_residuals(h0, h_iter, h_pond0, h_pond_iter, h_surf_net, &
                                           & h_e_pond, h_sink, h_source, q_face_step_iter,   &
                                           & balance_residual_iter, total_balance_residual_iter)
        current_balance_norm = max(maxval(abs(balance_residual_iter(:))), abs(total_balance_residual_iter))
        resid_tol = 1.e-6_rk + 1.e-3_rk * max(current_balance_norm, pars%h_converg)

        ! ---------------- One modified Picard step in psi ----------------

        call solve_richards_picard_step(dt_hr, h0, h_iter, psi_old, thickness, z_mid, &
                                      & k_old, k_sat, cap_old, h_pond_mean,        &
                                      & h_pond_after_evap / dt_hr, use_head_bottom,        &
                                      & z_wt, h_sink, h_source, psi_trial, omega_max)

        accepted_step = .false.
        best_balance_norm = huge(1._rk)
        omega_try = omega_max

        do ls_iter = 1, 8
            call apply_picard_update(psi_old, psi_trial, omega_try, psi_new)

            call build_hydraulic_state_from_psi(s_id, psi_new, thickness, k_sat, z_mid, &
                                              & h_new, head_new, k_new, cap_new)

            call build_face_fluxes_from_state(thickness, z_mid, head_new, k_new, k_sat, &
                                            & h_pond_mean, h_pond_after_evap / dt_hr,    &
                                            & use_head_bottom, z_wt, q_face_rate_new)

            q_face_step_new(:) = q_face_rate_new(:) * dt_hr
            q_face_step_new(1) = max(0._rk, q_face_step_new(1))
            h_pond_new = max(0._rk, h_pond_sub0 - h_e_pond - q_face_step_new(1))

            call compute_water_balance_residuals(h0, h_new, h_pond0, h_pond_new, h_surf_net,  &
                                               & h_e_pond, h_sink, h_source, q_face_step_new, &
                                               & balance_residual_lyr, total_balance_residual)
            call compute_modified_picard_balance_residuals(h0, h_iter, psi_old, psi_new,      &
                                                         & cap_old, h_pond0, h_pond_new,       &
                                                         & h_surf_net, h_e_pond, h_sink,       &
                                                         & h_source, q_face_step_new,           &
                                                         & storage_change_picard,               &
                                                         & balance_residual_picard_lyr,         &
                                                         & soil_change_picard,                  &
                                                         & total_balance_residual_picard)

            candidate_balance_norm = max(maxval(abs(balance_residual_lyr(:))), abs(total_balance_residual))

            if (candidate_balance_norm < best_balance_norm) then
                best_balance_norm = candidate_balance_norm
                psi_best(:) = psi_new(:)
                h_best(:) = h_new(:)
                head_best(:) = head_new(:)
                k_best(:) = k_new(:)
                cap_best(:) = cap_new(:)
                h_pond_best = h_pond_new
            end if

            if (candidate_balance_norm <= current_balance_norm + resid_tol .or. &
                candidate_balance_norm <= pars%h_converg) then
                accepted_step = .true.
                exit
            end if

            omega_try = 0.5_rk * omega_try
        end do

        if (.not. accepted_step) then
            psi_new(:) = psi_best(:)
            h_new(:) = h_best(:)
            head_new(:) = head_best(:)
            k_new(:) = k_best(:)
            cap_new(:) = cap_best(:)
            h_pond_new = h_pond_best

            call build_face_fluxes_from_state(thickness, z_mid, head_new, k_new, k_sat, &
                                            & h_pond_mean, h_pond_after_evap / dt_hr,    &
                                            & use_head_bottom, z_wt, q_face_rate_new)

            q_face_step_new(:) = q_face_rate_new(:) * dt_hr
            q_face_step_new(1) = max(0._rk, q_face_step_new(1))

            call compute_water_balance_residuals(h0, h_new, h_pond0, h_pond_new, h_surf_net,  &
                                               & h_e_pond, h_sink, h_source, q_face_step_new, &
                                               & balance_residual_lyr, total_balance_residual)
            call compute_modified_picard_balance_residuals(h0, h_iter, psi_old, psi_new,      &
                                                         & cap_old, h_pond0, h_pond_new,       &
                                                         & h_surf_net, h_e_pond, h_sink,       &
                                                         & h_source, q_face_step_new,           &
                                                         & storage_change_picard,               &
                                                         & balance_residual_picard_lyr,         &
                                                         & soil_change_picard,                  &
                                                         & total_balance_residual_picard)
        end if

        dbg_should_sample = (iteration == 1 .or. mod(iteration, 5) == 0 .or. &
                           & iteration == max(pars%n_iterations, 1))
        if (dbg_should_sample .and. dbg_nsamp < dbg_maxsamp) then
            dbg_nsamp = dbg_nsamp + 1
            dbg_iter(dbg_nsamp) = iteration
            dbg_h_new(:, dbg_nsamp) = h_new(:)
            dbg_h_old(:, dbg_nsamp) = h_old(:)
            dbg_q_perc(:, dbg_nsamp) = q_face_step_new(2:)
            dbg_h_t(:, dbg_nsamp) = h_t(:)
            dbg_storage(:, dbg_nsamp) = h_new(:) - h0(:)
            dbg_storage_picard(:, dbg_nsamp) = storage_change_picard(:)
            dbg_face_in(:, dbg_nsamp) = q_face_step_new(1:nly)
            dbg_face_out(:, dbg_nsamp) = q_face_step_new(2:nly+1)
            dbg_source(:, dbg_nsamp) = h_source(:)
            dbg_sink(:, dbg_nsamp) = h_sink(:)
            dbg_layer_res(:, dbg_nsamp) = balance_residual_lyr(:)
            dbg_layer_res_picard(:, dbg_nsamp) = balance_residual_picard_lyr(:)
            dbg_h_e(dbg_nsamp) = h_e_pond + h_e_soil_used
            dbg_h_inf(dbg_nsamp) = q_face_step_new(1)
            dbg_h_rain(dbg_nsamp) = h_surf_net
            dbg_soil_change(dbg_nsamp) = sum(h_new - h0)
            dbg_soil_change_picard(dbg_nsamp) = soil_change_picard
            dbg_pond_change(dbg_nsamp) = h_pond_new - h_pond0
            dbg_surface_in(dbg_nsamp) = h_surf_net
            dbg_pond_evap(dbg_nsamp) = h_e_pond
            dbg_soil_evap(dbg_nsamp) = h_e_soil_used
            dbg_bottom_flux(dbg_nsamp) = q_face_step_new(nly+1)
            dbg_total_res(dbg_nsamp) = total_balance_residual
            dbg_total_res_picard(dbg_nsamp) = total_balance_residual_picard
        end if

        diff_h_lyr(:) = abs(h_new(:) - h_old(:))
        do i = 1, nly
            diff_q_lyr(i) = max(abs(q_face_step_new(i) - q_face_step_old(i)), &
                                abs(q_face_step_new(i+1) - q_face_step_old(i+1)))
        end do

        diff_h   = maxval(diff_h_lyr(:))
        diff_p   = abs(h_pond_new - h_pond_old)
        diff_q   = maxval(diff_q_lyr(:))
        diff_b   = max(maxval(abs(balance_residual_lyr(:))), abs(total_balance_residual))

        if (max(diff_h, max(diff_p, max(diff_q, diff_b))) <= pars%h_converg .and. &
            all(h_new(:) >= h_res(:) - pars%h_converg)) then
            is_stable = .true.
            exit
        end if

        call update_smart_refine_suggestion(iteration, hr_fracs, prev_diff_b, diff_b, &
                                          & suggested_hr_fracs, should_refine_early)
        if (should_refine_early) exit

        ! prepare next iteration
        prev_diff_b   = diff_b
        h_old(:)     = h_new(:)
        psi_old(:)   = psi_new(:)
        h_pond_old   = h_pond_new
        h_pond_mean  = 0.5_rk * (h_pond_sub0 + h_pond_new)
        q_face_step_old(:) = q_face_step_new(:)

    end do

    if (arg%verbose .and. track_failure .and. .not. is_stable) then
        if (is_control_cell(cell)) then
            do i = 1, dbg_nsamp
                call print_iterations_log(date, hr, step, dt_hr, dbg_iter(i), cell,        &
                                        & dbg_h_new(:, i), dbg_h_old(:, i), h0,             &
                                        & dbg_q_perc(:, i), dbg_h_t(:, i),                  &
                                        & dbg_h_e(i), dbg_h_inf(i), dbg_h_rain(i))
                call print_balance_diagnostics(date, hr, step, dt_hr, dbg_iter(i), cell, &
                                             & dbg_storage(:, i), dbg_storage_picard(:, i), &
                                             & dbg_face_in(:, i), dbg_face_out(:, i),       &
                                             & dbg_source(:, i), dbg_sink(:, i),            &
                                             & dbg_layer_res(:, i),                         &
                                             & dbg_layer_res_picard(:, i),                  &
                                             & dbg_soil_change(i), dbg_soil_change_picard(i), &
                                             & dbg_pond_change(i), dbg_surface_in(i),       &
                                             & dbg_pond_evap(i), dbg_soil_evap(i),          &
                                             & dbg_bottom_flux(i), dbg_total_res(i),        &
                                             & dbg_total_res_picard(i))
            end do
        end if
        call print_failure_tracker(date, hr, step, dt_hr, iter_last, cell, diff_h_lyr, diff_p,  &
                                 & diff_q_lyr, balance_residual_lyr, total_balance_residual,     &
                                 & balance_residual_picard_lyr, total_balance_residual_picard,   &
                                 & pars%h_converg)
    end if

    ! ---------------- commit + accumulate outputs for this substep ----------------

    is_below_res(:) = h_new(:) < h_res(:) - pars%h_converg
    if (any(is_below_res(:))) then
        i = findloc(is_below_res(:), .true., dim=1)
        if (i /= 0) then
            call logw("Layer moisture below residual after Richards step: h="// &
                     &ftop(h_new(i))//" res="//ftop(h_res(i)), date, cell, i, hr)
        end if
        h_new(:) = max(h_new(:), h_res(:))
        call initialize_pressure_head_from_storage(s_id, h_new, thickness, psi_fix)
        where (is_below_res(:))
            psi_new(:) = psi_fix(:)
        end where
    end if

    h_pond      = h_pond_new
    lyr(:)%h   = h_new(:)
    lyr(:)%psi = psi_new(:)

    h_e_hour             = h_e_hour             + (h_e_pond + h_e_soil_used)
    h_inf_hour           = h_inf_hour           + q_face_step_new(1)
    lyr(:)%h_t_24(hr)    = lyr(:)%h_t_24(hr)    + h_t(:)
    do i = 1, nly
        lyr(i)%h_perc_24(hr) = lyr(i)%h_perc_24(hr) + q_face_step_new(i+1)
    end do

end subroutine iterate_profile_balance

subroutine update_smart_refine_suggestion(iteration, hr_fracs, prev_diff_b, diff_b, &
                                        & suggested_hr_fracs, should_refine_early)

    integer, intent(in) :: iteration, hr_fracs
    real(rk), intent(in) :: prev_diff_b, diff_b
    integer, intent(inout) :: suggested_hr_fracs
    logical, intent(out) :: should_refine_early

    real(rk) :: rho_iter, remaining_iterations, predicted_iterations
    real(rk) :: refine_ratio

    should_refine_early = .false.

    ! Predictive refinement is only a performance shortcut for intermediate
    ! timestep levels. At the finest allowed timestep we always use the full
    ! Picard budget before declaring failure.
    if (.not. smart_refine_enabled) return
    if (hr_fracs >= pars%max_hr_frac) return
    ! Need one previous residual to estimate the local contraction rate.
    if (iteration < 2) return
    if (diff_b <= pars%h_converg) return

    rho_iter = diff_b / max(prev_diff_b, tiny(1._rk))
    remaining_iterations = real(max(pars%n_iterations - iteration, 0), rk)
    predicted_iterations = huge(1._rk)

    if (rho_iter > 0._rk .and. rho_iter < 0.995_rk) then
        predicted_iterations = log(pars%h_converg / diff_b) / log(rho_iter)
    end if

    if ((rho_iter >= 0.995_rk .and. diff_b > 2._rk * pars%h_converg) .or. &
        predicted_iterations > remaining_iterations + 2._rk) then
        refine_ratio = max(2._rk, sqrt(diff_b / max(pars%h_converg, tiny(1._rk))))
        suggested_hr_fracs = min(pars%max_hr_frac,                          &
                               & max(suggested_hr_fracs + 1,               &
                               & ceiling(suggested_hr_fracs * refine_ratio)))
        should_refine_early = .true.
    end if

end subroutine update_smart_refine_suggestion

subroutine limit_layer_sinks(h0, h_res, h_source, h_t_pot, h_e_soil_pot, h_t, h_e_soil, h_sink)

    real(rk), intent(in) :: h0(:), h_res(:), h_source(:), h_t_pot(:), h_e_soil_pot
    real(rk), intent(out) :: h_t(:), h_e_soil, h_sink(:)

    integer :: i, nly
    real(rk) :: avail_i, demand_i, extract_i, scale

    nly = size(h0)

    h_t(:) = 0._rk
    h_sink(:) = 0._rk
    h_e_soil = 0._rk

    demand_i = h_t_pot(1) + h_e_soil_pot
    avail_i = max(0._rk, h0(1) - h_res(1)) + max(0._rk, h_source(1))
    extract_i = min(demand_i, avail_i)

    if (demand_i > 0._rk) then
        scale = extract_i / demand_i
        h_t(1) = h_t_pot(1) * scale
        h_e_soil = h_e_soil_pot * scale
    end if
    h_sink(1) = h_t(1) + h_e_soil

    do i = 2, nly
        demand_i = h_t_pot(i)
        avail_i = max(0._rk, h0(i) - h_res(i)) + max(0._rk, h_source(i))
        h_t(i) = min(demand_i, avail_i)
        h_sink(i) = h_t(i)
    end do

end subroutine limit_layer_sinks

subroutine update_pond_evap(h_pond0, h_pond_mean, h_et0, kc_b, kc_max, few, &
                          & h_e_pond, h_pond_after_evap, pond_time_frac)

    real(rk), intent(in) :: h_pond0, h_pond_mean, h_et0, kc_b, kc_max, few
    real(rk), intent(out) :: h_e_pond, h_pond_after_evap, pond_time_frac
    real(rk) :: h_e_pot

    if (h_pond_mean <= 0._rk) then
        h_e_pond = 0._rk
        h_pond_after_evap = h_pond0
        pond_time_frac = 0._rk
        return
    end if

    h_e_pot = h_et0 * (kc_max - kc_b) * few

    pond_time_frac = min(1._rk, h_pond_mean / positive(h_e_pot))

    h_e_pond = pond_time_frac * h_e_pot
    h_pond_after_evap = max(0._rk, h_pond0 - h_e_pond)

end subroutine update_pond_evap

! triggers once at the beginning of the day if there is ponding. Decides how much to drain based on decision table and/or slope and max pond height
! todo: consider splitting this into two subroutines: one for farmer decision-based drainage, and one for drainage based on slope and max pond height
!       The first one should be called at the beginning of the day; the second at the end or during the hourly loop
!       But: decision table weir height should be able to affect the max pond height used in the second part... so maybe keeping them together is better after all
subroutine drain_pond(slope, cell_area, h_pond, h_drain,                            &!<--actual input/outputs
                     & dtbl_args, cell, date, c_id, s_id, irr_method, et_frac, p_raw)!<--needed for consult_decision_table()
    real(rk), intent(in) :: slope, p_raw, cell_area, dtbl_args(:)
    integer, intent(in) :: cell, c_id, s_id, irr_method
    real(rk), dimension(:), intent(in) :: et_frac
    character(len=10), intent(in) :: date
    real(rk), intent(inout) :: h_pond
    real(rk), intent(out) :: h_drain

    logical :: weir_is_open
    real(rk) :: weir_height, h_drain_cap, h_pond_max, cell_side_length, spill_distance, h_dz, h_edge, h_spill
    h_drain = 0._rk

    ! use irr_method's specific h_pond_max, if defined; otherwise use global value
    h_pond_max = merge(irr_db(irr_method)%h_pond_max, pars%h_pond_max, irr_db(irr_method)%h_pond_max /= no_value)

    call consult_decision_table('drain_pond', dtbl_args, cell, date,                                     &
                                weir_is_open, out1=weir_height, out2=h_drain_cap,                        &
                                c_id=c_id, s_id=s_id, irr_method=irr_method, et_frac=et_frac, p_raw=p_raw)

    if (weir_is_open) then
        if (weir_height < 0._rk .or. weir_height == no_value .or. weir_height > h_pond_max) then
            call loge("Weir height specified in decision table ("//ftop(weir_height)//" mm) is invalid."//&
                     & "It must be between 0 and "//ftop(h_pond_max)//" mm. Double-check your decision table.", date, cell)
        end if
        h_pond_max = weir_height
    end if

    if (h_pond_max <= 0._rk) then ! No storage allowed: drain everything (or up to cap)
        h_drain = h_pond
        if (h_drain_cap /= no_value) h_drain = min(h_drain, h_drain_cap)
        h_drain = min(h_drain, h_pond)
        h_pond = h_pond - h_drain
        return
    end if

    ! --------------------todo: double-check the geometry logic here----------------------
    ! Assumes that the cell is squared and the slope is orthogonal to one side of the cell (pretty big assumption!)
    cell_side_length = sqrt(cell_area)
    spill_distance = 0.5_rk * cell_side_length !or: min(0.5_rk * cell_side_length, pars%spill_length_m)
    ! Note: using 0.5*cell_side_length, drainage becomes strongly grid-size dependent.
    ! Future: consider capping it by a physical micro-scale (bund spacing / furrow spacing / roughness scale) represented by pars%spill_length_m

    ! Vertical drop from center to spill edge [mm]
    h_dz = slope * spill_distance * 1000._rk

    ! Depth at the downslope edge (since ground is lower there) [mm]
    h_edge = h_pond + h_dz

    ! How much must leave instantly to bring edge back to the lip [mm]
    h_spill = max(0._rk, h_edge - h_pond_max)
    ! ------------------------------------------------------------------------------------

    h_drain = min(h_spill, h_pond)

    if (h_drain_cap /= no_value) h_drain = min(h_drain, h_drain_cap)

    h_pond = h_pond - h_drain
end subroutine drain_pond

end module mod_solve_balance
