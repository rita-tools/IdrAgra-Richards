module mod_solve_balance
use mod_databases, only: soil_db, crop_db, irr_db, van_genuchten_params
use mod_soil, only: soil_layer_status, initialize_pressure_head, mvg_state_from_cached, get_modif_vg_slope
use mod_settings, only: pars, arg, opts, is_control_cell
use mod_utility, only: rk, positive, no_value, itop, ftop, ftoa, proportion, pause_and_stop
use mod_logger, only: loge, logw, logi
use mod_et, only: distribute_et, evaporate, get_wet_fraction, get_exposed_fraction, adjust_p, get_kc_max, calculate_stress
use mod_runoff, only: get_cn, get_runoff, calc_interception
use mod_richards, only: build_hydraulic_state, evaluate_current_state, compute_storage_slope, solve_richards, &
                      & damp_richards_solution, compute_water_balance_residuals
use mod_spacetime, only: to_hourly_et0, to_hourly_rain
use mod_output, only: print_iterations_log, print_balance_diagnostics, print_failure_tracker, &
                    & print_solver_trace, print_substep_bottom_diagnostics, print_hourly_storage_diagnostics
use mod_decision_tables, only: consult_decision_table
use mod_timing, only: iterate_profile_balance_time_s, timer_start, timer_stop_add
implicit none
private
public :: solve_cell_balance, reset_timestep_usage_counters, print_timestep_usage_summary

type iteration_diagnostics_buffer
    logical :: is_enabled = .false.
    integer :: sample_count = 0
    integer :: max_samples = 0
    integer, allocatable :: iteration(:)
    integer, allocatable :: ls_iter(:), used_fallback(:)
    real(rk), allocatable :: h_new(:,:), h_old(:,:), q_perc(:,:), h_t(:,:)
    real(rk), allocatable :: storage(:,:), storage_picard(:,:)
    real(rk), allocatable :: face_in(:,:), face_out(:,:)
    real(rk), allocatable :: sink(:,:)
    real(rk), allocatable :: layer_res(:,:), layer_res_picard(:,:)
    real(rk), allocatable :: h_e(:), h_inf(:), h_rain(:)
    real(rk), allocatable :: soil_change(:), soil_change_picard(:)
    real(rk), allocatable :: pond_change(:), surface_in(:)
    real(rk), allocatable :: pond_evap(:), soil_evap(:), bottom_flux(:)
    real(rk), allocatable :: total_res(:), total_res_picard(:)
    real(rk), allocatable :: omega(:), old_res_norm(:), selected_res_norm(:), best_res_norm(:)
    real(rk), allocatable :: diff_h_max(:), diff_p(:), diff_b(:)
    real(rk), allocatable :: max_layer_res(:), max_layer_res_picard(:)
    real(rk), allocatable :: max_dpsi_raw(:), max_dpsi_used(:)
end type iteration_diagnostics_buffer

integer(kind=8), allocatable :: accepted_hour_counts(:), unstable_hour_counts(:)
real(rk), parameter :: max_prescribed_wtable_depth_m = 1000._rk

contains

! solves soil balance for a single cell in a single day
subroutine solve_cell_balance(h_rain, h_et0, dlh,                          &!<--weather
                            & c_id, kc_b, lai, cn_pheno,                   &!<--crop
                            & s_id, h_pond, fw, fe, h_de, lyr,             &!<--soil
                            & h_e_24, h_inf_24, h_runoff, h_intercept_day, &!<--fluxes (actually some other fluxes are in "lyr" todo: eventually clean up)
                            & slope, irr_method, cell_area, wtable_z,      &!<--cell info
                            & h_irr, date, cell, kc_max, p_raw, dtbl_args  )!<--other

    character(len=10), intent(in) :: date
    real(rk), intent(in) :: h_rain, h_et0, kc_b, lai, slope, cn_pheno, kc_max, fe, dtbl_args(:), cell_area, wtable_z, dlh
    integer, intent(in) :: c_id, s_id, irr_method, cell
    real(rk), intent(inout) :: h_pond, fw, p_raw, h_irr, h_de
    type(soil_layer_status), intent(inout) :: lyr(:)
    real(rk), dimension(24), intent(inout) :: h_inf_24, h_e_24
    real(rk), intent(out) :: h_runoff, h_intercept_day

    real(rk), dimension(24) :: h_et0_24, h_irr_24, h_rain_24
    integer :: hr
    real(rk) :: cn, h_intercept, few, h_rain_net, h_irr_net, h_surf_drain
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

    call update_evap_depletion(h_de, s_id, h_e_24, h_inf_24, lyr(1)%h_t_24, lyr(1)%h_perc_24)

    ! Spreads daily values into hourly ones
    h_irr_24 = h_irr_net * irr_db(irr_method)%irr_hours
    h_rain_24 = to_hourly_rain(h_rain_net)
    h_et0_24 = to_hourly_et0(h_et0, dlh)

    ! ########## Hourly part ##########

    hour_by_hour: do hr = 1, 24

        call solve_profile_balance(date, hr, cell, s_id, h_rain_24(hr) + h_irr_24(hr), h_et0_24(hr), kc_b,     &
                                 & kc_max, p_raw, few, wtable_z, h_pond, h_de, lyr(:), h_e_24(hr), h_inf_24(hr))

    end do hour_by_hour

end subroutine solve_cell_balance

subroutine solve_profile_balance(date, hr, cell, s_id, h_inf_pot, h_et0, kc_b,              &
                               & kc_max, p_raw, few, wtable_z, h_pond, h_de, lyr, h_e, h_inf)

    character(len=10), intent(in) :: date
    integer, intent(in) :: hr, cell, s_id
    real(rk), intent(in) :: h_inf_pot, h_et0, kc_b, kc_max, p_raw, few, wtable_z
    real(rk), intent(inout) :: h_pond
    real(rk), intent(in) :: h_de
    type(soil_layer_status), intent(inout) :: lyr(:)
    real(rk), intent(out) :: h_e, h_inf

    integer :: split_level, hr_fracs, step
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

    split_level = 0
    try_fr: do while (split_level <= pars%max_hr_splits)

        hr_fracs = 2**split_level

        ! restore start-of-hour state for this attempt
        lyr(:)%h   = h_backup(:)
        lyr(:)%psi = psi_backup(:)
        h_pond     = pond_backup

        lyr(:)%h_t_24(hr)    = 0._rk
        lyr(:)%h_perc_24(hr) = 0._rk
        h_e   = 0._rk
        h_inf = 0._rk

        dt_hr = 1._rk / real(hr_fracs, rk)
        stable_all = .true.

        do step = 1, hr_fracs
            call iterate_profile_balance(date, cell, hr, step, hr_fracs, dt_hr, s_id, wtable_z, h_inf_pot*dt_hr, h_et0*dt_hr, &
                                       & kc_b, kc_max, p_raw, few, h_pond, h_de, lyr(:), h_e, h_inf, is_stable                )

            if (.not. is_stable) then
                if (split_level < pars%max_hr_splits) then
                    stable_all = .false.
                    split_level = split_level + 1
                    cycle try_fr
                else
                    unstable_flag = .true. ! Max precision reached: keep advancing the hour with the best stabilized state and flag it.
                end if
            end if
        end do

        if (stable_all) exit try_fr
    end do try_fr

    if (unstable_flag .and. is_control_cell(cell)) then
        call logw("soil moisture didn't reach stable state after"//itop(pars%n_iterations)//"iterations performed at a"//&
                 &ftop(60._rk/real(2**pars%max_hr_splits,rk))//"minutes time-step", date, cell, hour=hr                  )
    end if

    call register_accepted_hour_timestep(hr_fracs, unstable_flag)

    call write_hourly_storage_diagnostics(date, hr, hr_fracs, cell, s_id, lyr(:), h_e, h_inf)

end subroutine solve_profile_balance

pure integer function splits_from_hour_substeps(hr_fracs)
    integer, intent(in) :: hr_fracs
    integer :: effective_fracs

    effective_fracs = max(1, hr_fracs)
    splits_from_hour_substeps = 0

    do while (2**splits_from_hour_substeps < effective_fracs)
        splits_from_hour_substeps = splits_from_hour_substeps + 1
    end do
end function splits_from_hour_substeps

subroutine ensure_timestep_usage_counters()
    integer(kind=8), allocatable :: tmp(:)
    integer :: required_size

    required_size = max(1, pars%max_hr_splits + 1)

    if (.not. allocated(accepted_hour_counts)) then
        allocate(accepted_hour_counts(required_size), unstable_hour_counts(required_size))
        accepted_hour_counts(:) = 0_8
        unstable_hour_counts(:) = 0_8
        return
    end if

    if (size(accepted_hour_counts) >= required_size) return

    allocate(tmp(required_size))
    tmp(:) = 0_8
    tmp(1:size(accepted_hour_counts)) = accepted_hour_counts(:)
    call move_alloc(tmp, accepted_hour_counts)

    allocate(tmp(required_size))
    tmp(:) = 0_8
    tmp(1:size(unstable_hour_counts)) = unstable_hour_counts(:)
    call move_alloc(tmp, unstable_hour_counts)
end subroutine ensure_timestep_usage_counters

subroutine reset_timestep_usage_counters()
    call ensure_timestep_usage_counters()
    accepted_hour_counts(:) = 0_8
    unstable_hour_counts(:) = 0_8
end subroutine reset_timestep_usage_counters

subroutine register_accepted_hour_timestep(hr_fracs, was_unstable)
    integer, intent(in) :: hr_fracs
    logical, intent(in) :: was_unstable
    integer :: split_idx

    call ensure_timestep_usage_counters()

    split_idx = splits_from_hour_substeps(hr_fracs) + 1
    if (split_idx < 1 .or. split_idx > size(accepted_hour_counts)) return

    accepted_hour_counts(split_idx) = accepted_hour_counts(split_idx) + 1_8
    if (was_unstable) unstable_hour_counts(split_idx) = unstable_hour_counts(split_idx) + 1_8
end subroutine register_accepted_hour_timestep

subroutine print_timestep_usage_summary()
    integer :: split_level, hr_fracs, split_idx
    integer(kind=8) :: total_hours
    real(rk) :: minutes_per_substep, share
    character(len=32) :: count_txt, unstable_txt, share_txt
    character(len=256) :: line

    call ensure_timestep_usage_counters()
    total_hours = sum(accepted_hour_counts(:))

    call logi('Accepted hourly timestep usage (cell-hours; counters reset after warmup if warmup is enabled):')
    if (total_hours <= 0_8) then
        call logi('  no accepted hours were recorded.')
        return
    end if

    do split_idx = 1, size(accepted_hour_counts)
        if (accepted_hour_counts(split_idx) <= 0_8) cycle

        split_level = split_idx - 1
        hr_fracs = 2**split_level

        minutes_per_substep = 60._rk / real(hr_fracs, rk)
        share = 100._rk * real(accepted_hour_counts(split_idx), rk) / real(total_hours, rk)

        write(count_txt, '(I0)') accepted_hour_counts(split_idx)
        write(unstable_txt, '(I0)') unstable_hour_counts(split_idx)
        write(share_txt, '(F6.2)') share

        line = '  ' // trim(itop(split_level)) // ' splits -> ' // trim(itop(hr_fracs)) // ' substeps/hour (' // &
             & trim(ftoa(minutes_per_substep)) // ' min): ' // trim(count_txt) // ' cell-hours [' // &
             & trim(adjustl(share_txt)) // '%]'
        if (unstable_hour_counts(split_idx) > 0_8) then
            line = trim(line) // ', unstable carry-forward: ' // trim(unstable_txt)
        end if
        call logi(trim(line))
    end do
end subroutine print_timestep_usage_summary

subroutine iterate_profile_balance(date, cell, hr, step, hr_fracs, dt_hr, s_id, wtable_z, h_inf_pot, h_et0,    &
                                 & kc_b, kc_max, p_raw, few, h_pond, h_de, lyr, h_e_hour, h_inf_hour, is_stable)

    character(len=10), intent(in) :: date
    integer, intent(in) :: cell, hr, step, hr_fracs, s_id
    real(rk), intent(in) :: dt_hr, wtable_z, h_inf_pot, h_et0, kc_b, kc_max, p_raw, few
    type(soil_layer_status), intent(inout) :: lyr(:)
    real(rk), intent(inout) :: h_pond, h_e_hour, h_inf_hour
    real(rk), intent(in) :: h_de
    logical, intent(out) :: is_stable

    integer :: iteration, nly, line_search_iter_selected, stuck_fallback_count
    integer(kind=8) :: timer_clock_start
    logical :: use_head_bottom, should_refine_early, used_best_fallback, has_aitken_history
    type(iteration_diagnostics_buffer) :: diagnostics

    real(rk) :: z_wt
    real(rk) :: global_residual_old, resid_tolerance
    real(rk) :: diff_p, diff_b, residual_ratio
    real(rk) :: omega_selected, selected_balance_norm, best_balance_norm
    real(rk) :: max_dpsi_raw, max_dpsi_selected
    real(rk) :: h_e_pond, h_e_soil_used, pond_time_frac, h_pond_after_evap
    real(rk) :: bal_residual_tot, total_balance_residual_old, soil_change_picard, total_balance_residual_picard
    real(rk) :: h_pond_0, h_pond_sub0, h_pond_old, h_pond_new, h_pond_mean

    real(rk) :: thickness(size(lyr)), h_res(size(lyr)), k_sat(size(lyr)), z_mid(size(lyr))

    real(rk) :: h_0(size(lyr)), h_old(size(lyr)), h_new(size(lyr)), h_mean(size(lyr))
    real(rk) :: psi_old(size(lyr)), psi_richards(size(lyr)), psi_new(size(lyr))
    real(rk) :: prev_picard_correction(size(lyr)), prev_omega
    real(rk) :: head_old(size(lyr)), head_new(size(lyr))
    real(rk) :: k_old(size(lyr)), k_new(size(lyr))
    real(rk) :: storage_slope_old(size(lyr))

    real(rk) :: h_t(size(lyr)), h_sink(size(lyr))
    real(rk) :: q_face_step_old(size(lyr)+1), q_face_step_new(size(lyr)+1)
    real(rk) :: balance_residual_old(size(lyr)), bal_residual_lyr(size(lyr))
    real(rk) :: storage_change_picard(size(lyr)), balance_residual_picard_lyr(size(lyr))
    real(rk) :: diff_h_lyr(size(lyr))

    call timer_start(timer_clock_start)

    nly = size(lyr)
    z_wt = -wtable_z * 1000._rk

    thickness(:) = soil_db(s_id)%thickness(:)
    h_res(:) = soil_db(s_id)%t_res(:) * thickness(:)
    k_sat(:) = soil_db(s_id)%k_sat(:)
    z_mid(:) = soil_db(s_id)%geom%z_mid(:)

    use_head_bottom = has_prescribed_wtable(wtable_z)

    ! Initializes iteration variables
    h_0(:)      = lyr(:)%h
    h_old(:)    = lyr(:)%h
    h_mean(:)   = lyr(:)%h
    psi_old(:)  = lyr(:)%psi
    h_pond_0    = h_pond
    h_pond_sub0 = h_pond_0
    h_pond_old  = h_pond_sub0
    h_pond_mean = h_pond_sub0

    q_face_step_old(:) = 0._rk
    prev_picard_correction(:) = 0._rk
    prev_omega = 0._rk
    has_aitken_history = .false.
    stuck_fallback_count = 0

    call initialize_iteration_diagnostics(nly, hr_fracs, cell, diagnostics)

    ! Builds the starting hydraulic state for the first Picard iteration.
    ! Later iterations reuse the state accepted at the end of the previous one.
    call build_hydraulic_state(s_id, psi_old, thickness, k_sat, z_mid, h_old, head_old, k_old)

    ! Each iteration compares the current state ("_old") with a proposed state based on it ("_richards"),
    ! , and decides on a new state ("_new") that is either the Richards solution or a damped version of it.
    ! The new state can either be:
    !   accepted as the solution for the time-step;
    !   or used as a starting point for the next iteration ("_new" --> "_old").
    Picard: do iteration = 1, max(pars%n_iterations, 1)

        ! Calculates "sinks" (evaporation, transpiration) using the (assumed) average humidity during the time-step
        call update_substep_sink_terms(date, hr, cell, h_et0, kc_b, kc_max, p_raw, few, s_id, h_inf_pot,      &
                                     & h_pond_sub0, h_pond_mean, h_de, h_mean, h_0, h_res, lyr,               &
                                     & h_e_pond, h_pond_after_evap, pond_time_frac, h_t, h_e_soil_used, h_sink)

        ! Evaluates the _old soil state, computing the residual baseline used later to accept or reject updates
        ! Asks: how well does the current state match Darcy's law?
        !   or: If we were to accept the current state as the solution, how big would the imbalance be?
        call evaluate_current_state(dt_hr, h_0, h_old, thickness, z_mid, head_old, k_old, k_sat, h_pond_0,    &
                                  & h_pond_sub0, h_pond_mean, h_inf_pot, h_e_pond, h_pond_after_evap / dt_hr, &
                                  & use_head_bottom, z_wt, h_sink, q_face_step_old, balance_residual_old,     &
                                  & total_balance_residual_old, global_residual_old, resid_tolerance          )

        ! Computes the storage slope term for the current state to use in the Richards solver
        call compute_storage_slope(s_id, psi_old, thickness, q_face_step_old, h_sink, storage_slope_old)

        ! Solves the Richards system, proposing a new state (psi_richards)
        call solve_richards(dt_hr, h_0, h_old, psi_old, thickness, z_mid, k_old, k_sat, storage_slope_old,     &
                          & h_pond_mean, h_pond_after_evap / dt_hr, use_head_bottom, z_wt, h_sink, psi_richards)

        ! Decides whether to fully accept the new state or to damp it (i.e. progressively blend it with psi_old)
        call damp_richards_solution(dt_hr, s_id, h_0, h_old, psi_old, thickness, z_mid, k_old, k_sat, storage_slope_old,    &
                                  & h_pond_0, h_pond_sub0, h_pond_mean, h_inf_pot, h_e_pond, h_pond_after_evap / dt_hr,     &
                                  & use_head_bottom, z_wt, h_sink, psi_richards, prev_picard_correction, prev_omega,        &
                                  & has_aitken_history, global_residual_old, resid_tolerance, psi_new, h_new, head_new,     &
                                  & k_new, q_face_step_new, h_pond_new, storage_change_picard, balance_residual_picard_lyr, &
                                  & soil_change_picard, total_balance_residual_picard, bal_residual_lyr,                    &
                                  & bal_residual_tot, omega_selected, line_search_iter_selected, used_best_fallback,        &
                                  &  selected_balance_norm, best_balance_norm, max_dpsi_raw, max_dpsi_selected              )

        ! Decides whether this is a stable solution for this time-step (if so, leaves the Picard loop)
        call evaluate_stable_state(h_new, h_old, h_pond_new, h_pond_old, bal_residual_tot, diff_h_lyr, diff_p, diff_b, is_stable)
        call store_iteration_diagnostics(diagnostics, iteration, h_new, h_old, h_0, q_face_step_new, h_t, h_sink,            &
                                       & storage_change_picard, bal_residual_lyr, balance_residual_picard_lyr,               &
                                       & h_e_pond, h_e_soil_used, h_inf_pot, h_pond_0, h_pond_new, soil_change_picard,       &
                                       & bal_residual_tot, total_balance_residual_picard, diff_h_lyr, diff_p, diff_b,        &
                                       & global_residual_old, omega_selected, line_search_iter_selected, used_best_fallback, &
                                       & selected_balance_norm, best_balance_norm, max_dpsi_raw, max_dpsi_selected           )
        if (is_stable) exit

        residual_ratio = selected_balance_norm / max(global_residual_old, tiny(1._rk))
        call update_stuck_fallback_refine_suggestion(hr_fracs, used_best_fallback, line_search_iter_selected,    &
                                                   & residual_ratio, selected_balance_norm, global_residual_old, &
                                                   & resid_tolerance, stuck_fallback_count, should_refine_early  )
        if (should_refine_early) exit

        ! Prepares the next iteration
        h_old(:)          = h_new(:)
        h_pond_old        = h_pond_new
        psi_old(:)        = psi_new(:)
        head_old(:)       = head_new(:)
        k_old(:)          = k_new(:)
        q_face_step_old(:)= q_face_step_new(:)

        h_pond_mean = 0.5_rk * (h_pond_sub0 + h_pond_new)
        h_mean(:)   = 0.5_rk * (h_0(:)      + h_new(:)  )

    end do Picard

    call write_failure_diagnostics(date, hr, step, dt_hr, cell, min(iteration, pars%n_iterations), h_0, diagnostics,           &
                                 & diff_h_lyr, diff_p, bal_residual_tot, total_balance_residual_picard, h_new, h_res, is_stable)

    if (.not. is_stable) then
        if (hr_fracs >= 2**pars%max_hr_splits) then
            ! At the finest allowed split we must keep the hour moving, so re-anchor psi to h
            ! and carry forward the best available state. At coarser splits the caller retries
            ! the whole hour from backup, so stabilizing here would be wasted work.
            call stabilize_unstable_state(dt_hr, s_id, thickness, z_mid, k_sat, h_0, h_pond_0, h_pond_sub0, &
                                        & h_pond_mean, h_inf_pot, h_e_pond, h_pond_after_evap / dt_hr,      &
                                        & use_head_bottom, z_wt, h_sink, h_new, psi_new, head_new, k_new,   &
                                        &  q_face_step_new, h_pond_new, bal_residual_lyr, bal_residual_tot  )
        else
            call timer_stop_add(timer_clock_start, iterate_profile_balance_time_s)
            return
        end if
    end if

    call finalize_substep_state(date, cell, hr, s_id, thickness, h_res, h_new, psi_new, h_pond_new, h_e_pond, &
                              & h_e_soil_used, q_face_step_new, h_t, lyr, h_pond, h_e_hour, h_inf_hour        )
    call write_substep_bottom_diagnostics(date, hr, step, dt_hr, min(iteration, pars%n_iterations), cell, s_id, &
                                        & k_sat, use_head_bottom, h_new, psi_new, q_face_step_new               )

    call timer_stop_add(timer_clock_start, iterate_profile_balance_time_s)

end subroutine iterate_profile_balance

pure logical function has_prescribed_wtable(wtable_z)
    real(rk), intent(in) :: wtable_z

    ! The no-groundwater sentinel used by standalone/interoperability code is
    ! 9999 m. Any realistic finite depth is interpreted as a prescribed
    ! groundwater level, even when it lies below the modelled profile.
    has_prescribed_wtable = (wtable_z < max_prescribed_wtable_depth_m)
end function has_prescribed_wtable

subroutine stabilize_unstable_state(dt_hr, s_id, thickness, z_mid, k_sat, h_0, h_pond0, h_pond_sub0,         &
                                  & h_pond_mean, h_inf_pot, h_e_pond, q_top_supply,                          &
                                  & use_head_bottom, z_wt, h_sink, h_new, psi_new, head_new, k_new,          &
                                  & q_face_step_new, h_pond_new, balance_residual_lyr, total_balance_residual)

    real(rk), intent(in) :: dt_hr, thickness(:), z_mid(:), k_sat(:), h_0(:)
    real(rk), intent(in) :: h_pond0, h_pond_sub0, h_pond_mean, h_inf_pot, h_e_pond, q_top_supply, z_wt
    real(rk), intent(in) :: h_sink(:)
    integer, intent(in) :: s_id
    logical, intent(in) :: use_head_bottom
    real(rk), intent(inout) :: h_new(:), psi_new(:), head_new(:), k_new(:), q_face_step_new(:), h_pond_new
    real(rk), intent(inout) :: balance_residual_lyr(:), total_balance_residual

    real(rk) :: global_residual_dummy, resid_tolerance_dummy
    real(rk) :: bottom_out, bottom_out_closed, h_pond_closed, q_top_closed, sink_total, soil_change

    call initialize_pressure_head(s_id, h_new, thickness, psi_new)
    call build_hydraulic_state(s_id, psi_new, thickness, k_sat, z_mid, h_new, head_new, k_new)
    call evaluate_current_state(dt_hr, h_0, h_new, thickness, z_mid, head_new, k_new, k_sat,          &
                              & h_pond0, h_pond_sub0, h_pond_mean, h_inf_pot, h_e_pond, q_top_supply, &
                              & use_head_bottom, z_wt, h_sink, q_face_step_new, balance_residual_lyr, &
                              & total_balance_residual, global_residual_dummy, resid_tolerance_dummy  )

    soil_change = sum(h_new(:) - h_0(:))
    sink_total = sum(h_sink(:)) + h_e_pond
    bottom_out = q_face_step_new(size(q_face_step_new))

    ! Emergency carry-forward states are not guaranteed to satisfy Richards'
    ! layer equations. Preserve total water mass by assigning the remaining
    ! residual to pond storage whenever the implied pond is physically possible.
    h_pond_closed = h_pond0 + h_inf_pot - sink_total - bottom_out - soil_change
    if (h_pond_closed >= 0._rk) then
        h_pond_new = h_pond_closed
        q_top_closed = h_pond_sub0 + h_inf_pot - h_e_pond - h_pond_new
        q_face_step_new(1) = max(0._rk, q_top_closed)
    else
        ! If closing via pond would require negative water depth, keep pond at
        ! zero and close the emergency state through the bottom boundary flux.
        ! This is preferable to carrying an impossible negative storage change.
        h_pond_new = 0._rk
        q_face_step_new(1) = max(0._rk, h_pond_sub0 + h_inf_pot - h_e_pond)
        bottom_out_closed = h_inf_pot - sink_total - soil_change - (h_pond_new - h_pond0)
        q_face_step_new(size(q_face_step_new)) = bottom_out_closed
    end if

    call compute_water_balance_residuals(h_0, h_new, h_pond0, h_pond_new, h_inf_pot, h_e_pond, h_sink, &
                                       & q_face_step_new, balance_residual_lyr, total_balance_residual )

end subroutine stabilize_unstable_state

subroutine write_substep_bottom_diagnostics(date, hr, step, dt_hr, iteration, cell, s_id, k_sat, &
                                          & use_head_bottom, h_new, psi_new, q_face_step_new)
    character(len=10), intent(in) :: date
    integer, intent(in) :: hr, step, iteration, cell, s_id
    logical, intent(in) :: use_head_bottom
    real(rk), intent(in) :: dt_hr, k_sat(:), h_new(:), psi_new(:), q_face_step_new(:)

    integer :: bottom_layer
    real(rk) :: theta_bottom, kr_bottom, q_bot_free_drainage

    if (.not. is_control_cell(cell)) return

    bottom_layer = size(h_new)
    call mvg_state_from_cached(s_id, bottom_layer, psi_new(bottom_layer), theta_bottom, kr_bottom)
    q_bot_free_drainage = merge(no_value, k_sat(bottom_layer) * kr_bottom, use_head_bottom)

    call print_substep_bottom_diagnostics(date, hr, step, dt_hr, iteration, cell, bottom_layer, use_head_bottom, &
                                        & h_new(bottom_layer), psi_new(bottom_layer), theta_bottom, kr_bottom,   &
                                        & k_sat(bottom_layer), q_face_step_new(bottom_layer + 1), q_bot_free_drainage)
end subroutine write_substep_bottom_diagnostics

subroutine write_hourly_storage_diagnostics(date, hr, hr_fracs, cell, s_id, lyr, h_e, h_inf)
    character(len=10), intent(in) :: date
    integer, intent(in) :: hr, hr_fracs, cell, s_id
    type(soil_layer_status), intent(in) :: lyr(:)
    real(rk), intent(in) :: h_e, h_inf

    integer :: i, nly
    real(rk), parameter :: fd_eps_psi = 1._rk
    real(rk) :: thickness(size(lyr)), psi(size(lyr))
    real(rk) :: storage_slope(size(lyr)), q_face_hour(size(lyr)+1), sink_hour(size(lyr))
    real(rk) :: theta_i, kr_i, theta_minus, theta_plus, kr_dummy
    real(rk) :: c_theta_analytic, c_theta_fd, c_theta_solver, net_layer_in

    if (.not. is_control_cell(cell)) return

    nly = size(lyr)
    thickness(:) = soil_db(s_id)%thickness(:)
    psi(:) = lyr(:)%psi
    sink_hour(:) = 0._rk
    q_face_hour(:) = 0._rk
    q_face_hour(1) = h_inf
    do i = 1, nly
        sink_hour(i) = lyr(i)%h_t_24(hr)
        q_face_hour(i + 1) = lyr(i)%h_perc_24(hr)
    end do
    sink_hour(1) = sink_hour(1) + h_e

    call compute_storage_slope(s_id, psi, thickness, q_face_hour, sink_hour, storage_slope)

    do i = 1, nly
        call mvg_state_from_cached(s_id, i, psi(i), theta_i, kr_i)
        call mvg_state_from_cached(s_id, i, psi(i) - fd_eps_psi, theta_minus, kr_dummy)
        call mvg_state_from_cached(s_id, i, psi(i) + fd_eps_psi, theta_plus, kr_dummy)
        call get_modif_vg_slope(s_id, i, psi(i), c_theta_analytic)

        c_theta_fd = (theta_plus - theta_minus) / (2._rk * fd_eps_psi)
        c_theta_solver = storage_slope(i) / positive(thickness(i))
        net_layer_in = q_face_hour(i) - q_face_hour(i + 1) - sink_hour(i)

        call print_hourly_storage_diagnostics(date, hr, hr_fracs, cell, i, psi(i), theta_i, c_theta_analytic, &
                                            & c_theta_fd, c_theta_solver, storage_slope(i), net_layer_in)
    end do
end subroutine write_hourly_storage_diagnostics

subroutine update_substep_sink_terms(date, hr, cell, h_et0, kc_b, kc_max, p_raw, few, s_id, h_inf_pot, &
                                   & h_pond_sub0, h_pond_mean, h_de, h_eval, h_0, h_res, lyr,          &
                                   & h_e_pond, h_pond_after_evap, pond_time_frac, h_t, h_e_soil, h_sink)

    character(len=10), intent(in) :: date
    integer, intent(in) :: hr, cell
    integer, intent(in) :: s_id
    real(rk), intent(in) :: h_et0, kc_b, kc_max, p_raw, few
    real(rk), intent(in) :: h_inf_pot, h_pond_sub0, h_pond_mean, h_de, h_eval(:), h_0(:), h_res(:)
    type(soil_layer_status), intent(in) :: lyr(:)
    real(rk), intent(out) :: h_e_pond, h_pond_after_evap, pond_time_frac
    real(rk), intent(out) :: h_t(:), h_e_soil, h_sink(:)

    integer :: i
    real(rk) :: k_stress, h_de_eval

    ! --- Evaporation ---
    call update_pond_evap(h_pond_sub0, h_pond_mean, h_et0, kc_b, kc_max, few, h_e_pond, h_pond_after_evap, pond_time_frac)

    ! Infiltration joins the residual pond storage only after pond evaporation has been accounted for (to not overestimate evaporation)
    ! We let Richards decide whether to infiltrate it fully or partially, without having to switch between two different regimes (i.e. infiltration with or without ponding)
    h_pond_after_evap = max(0._rk, h_pond_sub0 + h_inf_pot - h_e_pond)
    h_de_eval = h_de
    h_e_soil = (1._rk - pond_time_frac) * evaporate(kc_b, h_de_eval, few, s_id, kc_max, h_et0)

    ! --- Transpiration ---
    do i = 1, size(h_0)
        if (lyr(i)%k_expl > 0._rk) then
            k_stress = calculate_stress(h_eval(i), lyr(i)%k_expl, s_id, i, p_raw)
            h_t(i) = h_et0 * lyr(i)%et_frac * k_stress * kc_b
        else
            h_t(i) = 0._rk
        end if
    end do

    h_sink(:) = h_t(:)
    h_sink(1) = h_sink(1) + h_e_soil

    ! Theoretically the combined effect of transpiration and evaporation COULD bring h below h_res
    if (any(h_sink(:) > h_0(:) - h_res(:))) then
        call loge("potential transpiration exceeds available water in at least one layer.", date, cell, hour=hr)
        h_sink(:) = min(h_sink(:), h_0(:) - h_res(:))
    end if

end subroutine update_substep_sink_terms

subroutine initialize_iteration_diagnostics(nly, hr_fracs, cell, diagnostics)
    integer, intent(in) :: nly, hr_fracs, cell
    type(iteration_diagnostics_buffer), intent(out) :: diagnostics

    ! Enable diagnostics only for control cells, verbose mode, and at the finest time-step
    diagnostics%is_enabled = (is_control_cell(cell) .and. arg%verbose .and. &
                            & hr_fracs == 2**pars%max_hr_splits)
    diagnostics%sample_count = 0
    diagnostics%max_samples = max(pars%n_iterations, 1)

    if (.not. diagnostics%is_enabled) return

    allocate(diagnostics%iteration(diagnostics%max_samples))
    allocate(diagnostics%ls_iter(diagnostics%max_samples))
    allocate(diagnostics%used_fallback(diagnostics%max_samples))
    allocate(diagnostics%h_new(nly, diagnostics%max_samples))
    allocate(diagnostics%h_old(nly, diagnostics%max_samples))
    allocate(diagnostics%q_perc(nly, diagnostics%max_samples))
    allocate(diagnostics%h_t(nly, diagnostics%max_samples))
    allocate(diagnostics%storage(nly, diagnostics%max_samples))
    allocate(diagnostics%storage_picard(nly, diagnostics%max_samples))
    allocate(diagnostics%face_in(nly, diagnostics%max_samples))
    allocate(diagnostics%face_out(nly, diagnostics%max_samples))
    allocate(diagnostics%sink(nly, diagnostics%max_samples))
    allocate(diagnostics%layer_res(nly, diagnostics%max_samples))
    allocate(diagnostics%layer_res_picard(nly, diagnostics%max_samples))
    allocate(diagnostics%h_e(diagnostics%max_samples))
    allocate(diagnostics%h_inf(diagnostics%max_samples))
    allocate(diagnostics%h_rain(diagnostics%max_samples))
    allocate(diagnostics%soil_change(diagnostics%max_samples))
    allocate(diagnostics%soil_change_picard(diagnostics%max_samples))
    allocate(diagnostics%pond_change(diagnostics%max_samples))
    allocate(diagnostics%surface_in(diagnostics%max_samples))
    allocate(diagnostics%pond_evap(diagnostics%max_samples))
    allocate(diagnostics%soil_evap(diagnostics%max_samples))
    allocate(diagnostics%bottom_flux(diagnostics%max_samples))
    allocate(diagnostics%total_res(diagnostics%max_samples))
    allocate(diagnostics%total_res_picard(diagnostics%max_samples))
    allocate(diagnostics%omega(diagnostics%max_samples))
    allocate(diagnostics%old_res_norm(diagnostics%max_samples))
    allocate(diagnostics%selected_res_norm(diagnostics%max_samples))
    allocate(diagnostics%best_res_norm(diagnostics%max_samples))
    allocate(diagnostics%diff_h_max(diagnostics%max_samples))
    allocate(diagnostics%diff_p(diagnostics%max_samples))
    allocate(diagnostics%diff_b(diagnostics%max_samples))
    allocate(diagnostics%max_layer_res(diagnostics%max_samples))
    allocate(diagnostics%max_layer_res_picard(diagnostics%max_samples))
    allocate(diagnostics%max_dpsi_raw(diagnostics%max_samples))
    allocate(diagnostics%max_dpsi_used(diagnostics%max_samples))

end subroutine initialize_iteration_diagnostics

subroutine store_iteration_diagnostics(diagnostics, iteration, h_new, h_old, h_0, q_face_step_new, &
                                     & h_t, h_sink, storage_change_picard,                        &
                                     & balance_residual_lyr, balance_residual_picard_lyr,         &
                                     & h_e_pond, h_e_soil_used, h_inf_pot, h_pond0, h_pond_new, &
                                     & soil_change_picard, total_balance_residual,                &
                                     & total_balance_residual_picard, diff_h_lyr, diff_p, diff_b,&
                                     & global_residual_old, omega_selected,                       &
                                     & line_search_iter_selected, used_best_fallback,             &
                                     & selected_balance_norm, best_balance_norm,                  &
                                     & max_dpsi_raw, max_dpsi_selected)

    type(iteration_diagnostics_buffer), intent(inout) :: diagnostics
    integer, intent(in) :: iteration
    real(rk), intent(in) :: h_new(:), h_old(:), h_0(:), q_face_step_new(:), h_t(:), h_sink(:)
    real(rk), intent(in) :: storage_change_picard(:), balance_residual_lyr(:), balance_residual_picard_lyr(:)
    real(rk), intent(in) :: h_e_pond, h_e_soil_used, h_inf_pot, h_pond0, h_pond_new
    real(rk), intent(in) :: soil_change_picard, total_balance_residual, total_balance_residual_picard
    real(rk), intent(in) :: diff_h_lyr(:), diff_p, diff_b, global_residual_old
    real(rk), intent(in) :: omega_selected, selected_balance_norm, best_balance_norm
    real(rk), intent(in) :: max_dpsi_raw, max_dpsi_selected
    integer, intent(in) :: line_search_iter_selected
    logical, intent(in) :: used_best_fallback

    integer :: sample_idx

    if (.not. diagnostics%is_enabled) return

    sample_idx = min(iteration, diagnostics%max_samples)
    diagnostics%sample_count = max(diagnostics%sample_count, sample_idx)

    diagnostics%iteration(sample_idx) = iteration
    diagnostics%ls_iter(sample_idx) = line_search_iter_selected
    diagnostics%used_fallback(sample_idx) = merge(1, 0, used_best_fallback)
    diagnostics%h_new(:, sample_idx) = h_new
    diagnostics%h_old(:, sample_idx) = h_old
    diagnostics%q_perc(:, sample_idx) = q_face_step_new(2:)
    diagnostics%h_t(:, sample_idx) = h_t
    diagnostics%storage(:, sample_idx) = h_new - h_0
    diagnostics%storage_picard(:, sample_idx) = storage_change_picard
    diagnostics%face_in(:, sample_idx) = q_face_step_new(1:size(h_new))
    diagnostics%face_out(:, sample_idx) = q_face_step_new(2:size(h_new)+1)
    diagnostics%sink(:, sample_idx) = h_sink
    diagnostics%layer_res(:, sample_idx) = balance_residual_lyr
    diagnostics%layer_res_picard(:, sample_idx) = balance_residual_picard_lyr
    diagnostics%h_e(sample_idx) = h_e_pond + h_e_soil_used
    diagnostics%h_inf(sample_idx) = q_face_step_new(1)
    diagnostics%h_rain(sample_idx) = h_inf_pot
    diagnostics%soil_change(sample_idx) = sum(h_new - h_0)
    diagnostics%soil_change_picard(sample_idx) = soil_change_picard
    diagnostics%pond_change(sample_idx) = h_pond_new - h_pond0
    diagnostics%surface_in(sample_idx) = h_inf_pot
    diagnostics%pond_evap(sample_idx) = h_e_pond
    diagnostics%soil_evap(sample_idx) = h_e_soil_used
    diagnostics%bottom_flux(sample_idx) = q_face_step_new(size(h_new) + 1)
    diagnostics%total_res(sample_idx) = total_balance_residual
    diagnostics%total_res_picard(sample_idx) = total_balance_residual_picard
    diagnostics%omega(sample_idx) = omega_selected
    diagnostics%old_res_norm(sample_idx) = global_residual_old
    diagnostics%selected_res_norm(sample_idx) = selected_balance_norm
    diagnostics%best_res_norm(sample_idx) = best_balance_norm
    diagnostics%diff_h_max(sample_idx) = maxval(diff_h_lyr)
    diagnostics%diff_p(sample_idx) = diff_p
    diagnostics%diff_b(sample_idx) = diff_b
    diagnostics%max_layer_res(sample_idx) = maxval(abs(balance_residual_lyr))
    diagnostics%max_layer_res_picard(sample_idx) = maxval(abs(balance_residual_picard_lyr))
    diagnostics%max_dpsi_raw(sample_idx) = max_dpsi_raw
    diagnostics%max_dpsi_used(sample_idx) = max_dpsi_selected

end subroutine store_iteration_diagnostics

subroutine write_failure_diagnostics(date, hr, step, dt_hr, cell, iter_last, h_0, diagnostics, &
                                   & diff_h_lyr, diff_p, total_balance_residual, total_balance_residual_picard, &
                                   & h_new, h_res, is_stable)

    character(len=10), intent(in) :: date
    integer, intent(in) :: hr, step, cell, iter_last
    real(rk), intent(in) :: dt_hr, h_0(:), diff_h_lyr(:), diff_p, total_balance_residual
    real(rk), intent(in) :: total_balance_residual_picard, h_new(:), h_res(:)
    type(iteration_diagnostics_buffer), intent(in) :: diagnostics
    logical, intent(in) :: is_stable
    integer :: sample_idx

    if (is_stable .or. .not. diagnostics%is_enabled) return

    do sample_idx = 1, diagnostics%sample_count
        call print_solver_trace(date, hr, step, dt_hr, diagnostics%iteration(sample_idx), cell,          &
                              & diagnostics%ls_iter(sample_idx), diagnostics%used_fallback(sample_idx),  &
                              & diagnostics%omega(sample_idx), diagnostics%old_res_norm(sample_idx),     &
                              & diagnostics%selected_res_norm(sample_idx), diagnostics%best_res_norm(sample_idx), &
                              & diagnostics%diff_h_max(sample_idx), diagnostics%diff_p(sample_idx),      &
                              & diagnostics%diff_b(sample_idx), diagnostics%max_layer_res(sample_idx),   &
                              & diagnostics%max_layer_res_picard(sample_idx), diagnostics%max_dpsi_raw(sample_idx), &
                              & diagnostics%max_dpsi_used(sample_idx))
    end do

    sample_idx = diagnostics%sample_count
    if (sample_idx <= 0) return

    call print_iterations_log(date, hr, step, dt_hr, diagnostics%iteration(sample_idx), cell, &
                            & diagnostics%h_new(:, sample_idx), diagnostics%h_old(:, sample_idx), &
                            & h_0, diagnostics%q_perc(:, sample_idx), diagnostics%h_t(:, sample_idx), &
                            & diagnostics%h_e(sample_idx), diagnostics%h_inf(sample_idx),         &
                            & diagnostics%h_rain(sample_idx))

    call print_balance_diagnostics(date, hr, step, dt_hr, diagnostics%iteration(sample_idx), cell, &
                                    & diagnostics%storage(:, sample_idx), diagnostics%storage_picard(:, sample_idx), &
                                    & diagnostics%face_in(:, sample_idx), diagnostics%face_out(:, sample_idx),       &
                                    & diagnostics%sink(:, sample_idx), diagnostics%layer_res(:, sample_idx),        &
                                    & diagnostics%layer_res_picard(:, sample_idx),                                   &
                                    & diagnostics%soil_change(sample_idx), diagnostics%soil_change_picard(sample_idx), &
                                    & diagnostics%pond_change(sample_idx), diagnostics%surface_in(sample_idx),       &
                                    & diagnostics%pond_evap(sample_idx), diagnostics%soil_evap(sample_idx),          &
                                    & diagnostics%bottom_flux(sample_idx), diagnostics%total_res(sample_idx),        &
                                    & diagnostics%total_res_picard(sample_idx))

    call print_failure_tracker(date, hr, step, dt_hr, iter_last, cell, diff_h_lyr, diff_p, &
                             & total_balance_residual, total_balance_residual_picard,       &
                             & minval(h_new - h_res), findloc(h_new - h_res, minval(h_new - h_res), dim=1), &
                             & pars%h_converg)

end subroutine write_failure_diagnostics

subroutine evaluate_stable_state(h_new, h_old, h_pond_new, h_pond_old, total_balance_residual, &
                               & diff_h_lyr, diff_p, diff_b, is_stable                         )
    real(rk), intent(in) :: h_new(:), h_old(:), h_pond_new, h_pond_old
    real(rk), intent(in) :: total_balance_residual
    real(rk), intent(out) :: diff_h_lyr(:), diff_p, diff_b
    logical, intent(out) :: is_stable

    diff_h_lyr(:) = abs(h_new - h_old)
    diff_p = abs(h_pond_new - h_pond_old)
    diff_b = abs(total_balance_residual)

    is_stable = max(maxval(diff_h_lyr), max(diff_p, diff_b)) <= pars%h_converg

end subroutine evaluate_stable_state

subroutine finalize_substep_state(date, cell, hr, s_id, thickness, h_res, h_new, psi_new, h_pond_new, h_e_pond, &
                                & h_e_soil_used, q_face_step_new, h_t, lyr, h_pond, h_e_hour, h_inf_hour        )
    character(len=10), intent(in) :: date
    integer, intent(in) :: cell, hr, s_id
    real(rk), intent(in) :: thickness(:), h_res(:), h_pond_new, h_e_pond, h_e_soil_used
    real(rk), intent(in) :: h_t(:), q_face_step_new(:)
    real(rk), intent(inout) :: h_new(:), psi_new(:), h_pond, h_e_hour, h_inf_hour
    type(soil_layer_status), intent(inout) :: lyr(:)

    logical :: is_below_res(size(h_new))
    real(rk) :: psi_fix(size(h_new))
    integer :: i, violating_layer

    is_below_res(:) = h_new(:) < h_res(:) - pars%h_converg
    if (any(is_below_res)) then
        violating_layer = findloc(is_below_res, .true., dim=1)
        if (violating_layer /= 0) then
            call logw("Layer moisture below residual after Richards step: h="// &
                     & ftop(h_new(violating_layer))//" res="//ftop(h_res(violating_layer)), &
                     & date, cell, violating_layer, hr)
        end if

        h_new(:) = max(h_new(:), h_res(:))
        call initialize_pressure_head(s_id, h_new, thickness, psi_fix)
        where (is_below_res)
            psi_new(:) = psi_fix(:)
        end where
    end if

    h_pond = h_pond_new
    lyr(:)%h = h_new
    lyr(:)%psi = psi_new

    h_e_hour = h_e_hour + (h_e_pond + h_e_soil_used)
    h_inf_hour = h_inf_hour + q_face_step_new(1)
    lyr(:)%h_t_24(hr) = lyr(:)%h_t_24(hr) + h_t(:)
    do i = 1, size(h_new)
        lyr(i)%h_perc_24(hr) = lyr(i)%h_perc_24(hr) + q_face_step_new(i + 1)
    end do

end subroutine finalize_substep_state

subroutine update_evap_depletion(h_de, s_id, h_e_24, h_inf_24, h_t_24, h_perc_24)
    real(rk), intent(inout) :: h_de
    integer, intent(in) :: s_id
    real(rk), intent(in) :: h_e_24(24), h_inf_24(24), h_t_24(24), h_perc_24(24)
    real(rk) :: h_perc_out

    h_perc_out = sum(max(h_perc_24, 0._rk))
    h_de = h_de + sum(h_e_24) + sum(h_t_24) + h_perc_out - sum(h_inf_24)
    h_de = min(soil_db(s_id)%tew, max(0._rk, h_de))
end subroutine update_evap_depletion

subroutine update_stuck_fallback_refine_suggestion(hr_fracs, used_best_fallback, line_search_iter_selected,  &
                                                 & residual_ratio, selected_balance_norm, current_balance_norm, &
                                                 & resid_tolerance, stuck_fallback_count,                       &
                                                 & should_refine_early                                          )
    integer, intent(in) :: hr_fracs, line_search_iter_selected
    logical, intent(in) :: used_best_fallback
    real(rk), intent(in) :: residual_ratio, selected_balance_norm, current_balance_norm, resid_tolerance
    integer, intent(inout) :: stuck_fallback_count
    logical, intent(out) :: should_refine_early

    logical :: is_stuck_fallback, has_clear_progress

    should_refine_early = .false.

    if (hr_fracs >= 2**pars%max_hr_splits) return

    has_clear_progress = (residual_ratio < 0.95_rk)
    is_stuck_fallback = used_best_fallback .and. line_search_iter_selected >= 7 .and. &
                      & (selected_balance_norm > current_balance_norm + resid_tolerance .or. residual_ratio >= 0.999_rk)

    if (is_stuck_fallback) then
        stuck_fallback_count = stuck_fallback_count + 1
    else if (has_clear_progress) then
        stuck_fallback_count = 0
    else if (.not. used_best_fallback) then
        stuck_fallback_count = max(0, stuck_fallback_count - 1)
    end if

    if (stuck_fallback_count < 2) return

    should_refine_early = .true.
end subroutine update_stuck_fallback_refine_suggestion

subroutine update_pond_evap(h_pond0, h_pond_mean, h_et0, kc_b, kc_max, few, &
                          & h_e_pond, h_pond_after_evap, pond_time_frac     )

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
                              & weir_is_open, out1=weir_height, out2=h_drain_cap,                        &
                              & c_id=c_id, s_id=s_id, irr_method=irr_method, et_frac=et_frac, p_raw=p_raw)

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
