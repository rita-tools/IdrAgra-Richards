module mod_solve_balance
use mod_databases, only: soil_db, crop_db, irr_db, van_genuchten_params
use mod_soil, only: soil_layer_status, initialize_pressure_head
use mod_settings, only: pars, opts
use mod_utility, only: rk, itop, ftop, ftoa, proportion
use mod_logger, only: loge, logw, logi
use mod_et, only: distribute_et, evaporate, get_wet_fraction, get_exposed_fraction, adjust_p, get_kc_max, calculate_stress
use mod_runoff, only: get_cn, get_runoff, calc_interception
use mod_richards, only: build_hydraulic_state, evaluate_current_state, correct_dh_dpsi,           &
                      & solve_richards, damp_richards_solution, compute_layer_balance_residuals
use mod_pond, only: update_pond_evap, get_active_pond_threshold, drain_pond_prescribed, drain_pond_excess
use mod_spacetime, only: to_hourly_et0, to_hourly_rain
implicit none
private
public :: solve_cell_balance, reset_timestep_usage_counters, print_timestep_usage_summary, print_nonconvergence_diagnostics

integer(kind=8), allocatable :: accepted_hour_counts(:), unstable_hour_counts(:)
integer(kind=8), allocatable :: cell_hour_counts(:), nonconvergence_counts(:)
real(rk), parameter :: nonconvergence_warning_threshold = 0.01_rk ! If more than this share of accepted hours for a cell are unstable at the end of simulation, print a warning with diagnostics.
real(rk), parameter :: max_prescribed_wtable_depth_m = 1000._rk

contains

! solves soil balance for a single cell in a single day
subroutine solve_cell_balance(h_rain, h_et0, dlh,                          &!<-- weather
                            & c_id, kc_b, lai, cn_pheno,                   &!<-- crop
                            & h_pond, fw, fe, h_de, lyr,                   &!<-- soil
                            & h_e_24, h_inf_24, h_preferential_flow_bottom_24, &!<-- fluxes
                            & h_runoff, h_intercept_day,                   &!<-- fluxes (actually some other fluxes are in "lyr" todo: eventually clean up)
                            & s_id, slope, irr_method, wtable_z,           &!<-- cell info
                            & h_irr, date, cell, kc_max, p_raw, dtbl_args  )!<-- misc.

    character(len=10), intent(in) :: date
    real(rk), intent(in) :: h_rain, h_et0, kc_b, lai, slope, cn_pheno, kc_max, fe, dtbl_args(:), wtable_z, dlh
    integer, intent(in) :: c_id, s_id, irr_method, cell
    real(rk), intent(inout) :: h_pond, fw, p_raw, h_irr, h_de
    type(soil_layer_status), intent(inout) :: lyr(:)
    real(rk), dimension(24), intent(inout) :: h_inf_24, h_e_24, h_preferential_flow_bottom_24
    real(rk), intent(out) :: h_runoff, h_intercept_day

    real(rk), dimension(24) :: h_et0_24, h_irr_24, h_rain_24
    integer :: hr
    real(rk) :: cn, h_intercept, few, h_rain_net, h_irr_net, h_surf_drain
    real(rk) :: h_rain_ground, h_irr_above, h_irr_ground
    real(rk) :: h_pond_threshold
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
    h_rain_ground = h_rain - h_intercept * proportion(h_rain, h_irr_above)
    h_irr_ground = merge(h_irr_above - h_intercept * proportion(h_irr_above, h_rain), h_irr_ground, h_irr_above > 0._rk)

    ! Calculates runoff from rain and/or irrigation*
    is_a_dry_but_closed_paddy = .false. ! future: implement this logic (how? needs a lot of info that we don't track). Most commonly, it can happen in the case of AWD.
    if (is_a_dry_but_closed_paddy) then
        h_runoff = 0._rk
    else if (h_rain_ground > 0._rk) then
        cn = get_cn(s_id, c_id, slope, lyr(1)%h, cn_pheno)
        h_runoff = get_runoff(cn, h_rain_ground) ! *Currently, runoff is not calculated for below-canopy irrigation, for consistency with v2.
                                                 ! The logic is that the farmer would not irrigate in a way that causes runoff.
                                                 ! todo: implement in a way that is reasonable (e.g. only for flood irrigation?)
    else
        h_runoff = 0._rk
    end if
    h_rain_net = h_rain_ground - h_runoff * proportion(h_rain_ground, h_irr_ground)
    h_irr_net = h_irr_ground - h_runoff * proportion(h_irr_ground, h_rain_ground)

    ! Calculates runoff from pond, if the decision table prescribes draining it today
    h_pond_threshold = get_active_pond_threshold(cell, irr_method)
    call drain_pond_prescribed(slope, h_pond, h_surf_drain, h_pond_threshold, dtbl_args, &
                             & cell, date, c_id, s_id, irr_method, lyr(:)%et_frac, p_raw )
    h_runoff = h_runoff + h_surf_drain

    call update_evap_depletion(h_de, s_id, h_e_24, h_inf_24, lyr(1)%h_preferential_flow_received_24, &
                             & lyr(1)%h_t_24, lyr(1)%h_perc_24                                      )

    ! Spreads daily values into hourly ones
    h_irr_24 = h_irr_net * irr_db(irr_method)%irr_hours
    h_rain_24 = to_hourly_rain(h_rain_net)
    h_et0_24 = to_hourly_et0(h_et0, dlh)

    ! ########## Hourly part ##########

    hour_by_hour: do hr = 1, 24

        call solve_profile_balance(date, hr, cell, s_id, h_rain_24(hr) + h_irr_24(hr), h_et0_24(hr), kc_b,               &
                                 & kc_max, p_raw, few, wtable_z, h_pond, h_de, lyr(:), h_e_24(hr), h_inf_24(hr),         &
                                 & h_preferential_flow_bottom_24(hr)                                                      )

        call drain_pond_excess(slope, h_pond_threshold, h_pond, h_surf_drain,                                         &
                             & is_surface_irrigating = h_irr_24(hr) > 0._rk .and. irr_db(irr_method)%h_fixed > 150._rk)
        h_runoff = h_runoff + h_surf_drain

    end do hour_by_hour

end subroutine solve_cell_balance

subroutine solve_profile_balance(date, hr, cell, s_id, h_inf_pot, h_et0, kc_b,                               &
                               & kc_max, p_raw, few, wtable_z, h_pond, h_de, lyr, h_e, h_inf,                &
                               & h_preferential_flow_bottom                                                   )

    character(len=10), intent(in) :: date
    integer, intent(in) :: hr, cell, s_id
    real(rk), intent(in) :: h_inf_pot, h_et0, kc_b, kc_max, p_raw, few, wtable_z
    real(rk), intent(inout) :: h_pond
    real(rk), intent(in) :: h_de
    type(soil_layer_status), intent(inout) :: lyr(:)
    real(rk), intent(out) :: h_e, h_inf, h_preferential_flow_bottom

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
    lyr(:)%h_preferential_flow_received_24(hr) = 0._rk
    h_e   = 0._rk
    h_inf = 0._rk
    h_preferential_flow_bottom = 0._rk

    unstable_flag = .false.

    split_level = 0
    hr_fracs = 1
    if (h_inf_pot > 0._rk .or. preferential_flow_can_activate(h_pond)) then
        split_level = min(2, pars%max_hr_splits) ! Enforces 15-minute steps during surface input or preferential-flow events.
                                                  ! Finer time-steps reduce the delay before new pond becomes eligible for preferential intake.
    end if
    try_fr: do while (split_level <= pars%max_hr_splits)

        hr_fracs = 2**split_level

        ! restore start-of-hour state for this attempt
        lyr(:)%h   = h_backup(:)
        lyr(:)%psi = psi_backup(:)
        h_pond     = pond_backup

        lyr(:)%h_t_24(hr)    = 0._rk
        lyr(:)%h_perc_24(hr) = 0._rk
        lyr(:)%h_preferential_flow_received_24(hr) = 0._rk
        h_e   = 0._rk
        h_inf = 0._rk
        h_preferential_flow_bottom = 0._rk

        dt_hr = 1._rk / real(hr_fracs, rk)
        stable_all = .true.

        do step = 1, hr_fracs
            call iterate_profile_balance(date, cell, hr, hr_fracs, dt_hr, s_id, wtable_z, h_inf_pot*dt_hr, h_et0*dt_hr, &
                                       & kc_b, kc_max, p_raw, few, h_pond, h_de, lyr(:), h_e, h_inf,                    &
                                       & h_preferential_flow_bottom, is_stable                                         )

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

    call register_cell_hour_result(cell, unstable_flag)

    call register_accepted_hour_timestep(hr_fracs, unstable_flag)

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
    integer :: required_size

    required_size = max(1, pars%max_hr_splits + 1)

    if (allocated(accepted_hour_counts)) then
        if (size(accepted_hour_counts) == required_size .and. allocated(unstable_hour_counts) .and. &
          & size(unstable_hour_counts) == required_size) return
        deallocate(accepted_hour_counts)
    end if
    if (allocated(unstable_hour_counts)) deallocate(unstable_hour_counts)

    allocate(accepted_hour_counts(required_size), unstable_hour_counts(required_size))
    accepted_hour_counts(:) = 0_8
    unstable_hour_counts(:) = 0_8
end subroutine ensure_timestep_usage_counters

subroutine reset_timestep_usage_counters()
    call ensure_timestep_usage_counters()
    call ensure_cell_convergence_counters()
    accepted_hour_counts(:) = 0_8
    unstable_hour_counts(:) = 0_8
    cell_hour_counts(:) = 0_8
    nonconvergence_counts(:) = 0_8
end subroutine reset_timestep_usage_counters

subroutine register_accepted_hour_timestep(hr_fracs, was_unstable)
    integer, intent(in) :: hr_fracs
    logical, intent(in) :: was_unstable
    integer :: split_idx

    split_idx = splits_from_hour_substeps(hr_fracs) + 1
    if (.not. allocated(accepted_hour_counts) .or. .not. allocated(unstable_hour_counts)) return
    if (split_idx < 1 .or. split_idx > size(accepted_hour_counts)) return

    !$omp atomic update
    accepted_hour_counts(split_idx) = accepted_hour_counts(split_idx) + 1_8
    if (was_unstable) then
        !$omp atomic update
        unstable_hour_counts(split_idx) = unstable_hour_counts(split_idx) + 1_8
    end if
end subroutine register_accepted_hour_timestep

subroutine ensure_cell_convergence_counters()
    integer :: required_size

    required_size = max(1, opts%tot_cells)

    if (allocated(cell_hour_counts)) then
        if (size(cell_hour_counts) == required_size .and. allocated(nonconvergence_counts) .and. &
          & size(nonconvergence_counts) == required_size) return
        deallocate(cell_hour_counts)
    end if
    if (allocated(nonconvergence_counts)) deallocate(nonconvergence_counts)

    allocate(cell_hour_counts(required_size), nonconvergence_counts(required_size))
    cell_hour_counts(:) = 0_8
    nonconvergence_counts(:) = 0_8
end subroutine ensure_cell_convergence_counters

subroutine register_cell_hour_result(cell, was_unstable)
    integer, intent(in) :: cell
    logical, intent(in) :: was_unstable

    if (.not. allocated(cell_hour_counts) .or. .not. allocated(nonconvergence_counts)) return
    if (cell < 1 .or. cell > size(nonconvergence_counts)) return

    !$omp atomic update
    cell_hour_counts(cell) = cell_hour_counts(cell) + 1_8
    if (was_unstable) then
        !$omp atomic update
        nonconvergence_counts(cell) = nonconvergence_counts(cell) + 1_8
    end if
end subroutine register_cell_hour_result

subroutine print_nonconvergence_diagnostics()
    integer :: cell
    real(rk) :: share
    character(len=32) :: count_txt, total_txt, share_txt

    call ensure_cell_convergence_counters()

    do cell = 1, size(nonconvergence_counts)
        if (cell_hour_counts(cell) <= 0_8) cycle
        share = real(nonconvergence_counts(cell), rk) / real(cell_hour_counts(cell), rk)
        if (share > nonconvergence_warning_threshold) then
            write(count_txt, '(I0)') nonconvergence_counts(cell)
            write(total_txt, '(I0)') cell_hour_counts(cell)
            write(share_txt, '(F6.2)') 100._rk * share
            call logw('soil moisture did not converge in '//trim(count_txt)//' of '//trim(total_txt)// &
                    & ' accepted hours ('//trim(adjustl(share_txt))//'%)', cell=cell)
        end if
    end do
end subroutine print_nonconvergence_diagnostics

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

pure logical function preferential_flow_can_activate(h_pond)
    real(rk), intent(in) :: h_pond

    preferential_flow_can_activate = opts%use_preferential_flow .and. &
                                   & pars%pf_max_rate > 0._rk .and. &
                                   & h_pond > pars%pf_pond_threshold
end function preferential_flow_can_activate

! Removes eligible water from the pre-existing pond and routes it through a
! negligible-storage preferential domain before Richards initializes the substep.
subroutine apply_preferential_flow(date, cell, hr, dt_hr, s_id, h_pond, lyr, &
                                 & h_received, h_bottom                       )
    character(len=10), intent(in) :: date
    integer, intent(in) :: cell, hr, s_id
    real(rk), intent(in) :: dt_hr
    real(rk), intent(inout) :: h_pond
    type(soil_layer_status), intent(inout) :: lyr(:)
    real(rk), intent(out) :: h_received(:), h_bottom

    integer :: i
    real(rk) :: h_pond_before, profile_storage_before, intake, in_profile
    real(rk) :: direct_bypass, carried_down, assigned_here, reaching_layer
    real(rk) :: accepted_here, capacity, profile_depth, z_top, z_bottom
    real(rk) :: survival_top, survival_bottom, weight_sum
    real(rk) :: mass_residual, mass_tolerance
    real(rk) :: thickness(size(lyr)), saturated_storage(size(lyr)), transfer_weight(size(lyr))

    h_received(:) = 0._rk
    h_bottom = 0._rk
    if (.not. preferential_flow_can_activate(h_pond)) return

    h_pond_before = h_pond
    profile_storage_before = sum(lyr(:)%h)
    intake = min(h_pond - pars%pf_pond_threshold, &
               & pars%pf_max_rate * dt_hr         )
    if (intake <= 0._rk) return

    ! The threshold is a retained pond depth, not merely an activation trigger.
    h_pond = h_pond - intake
    direct_bypass = intake * pars%pf_bypass_fraction
    in_profile = intake - direct_bypass

    thickness(:) = soil_db(s_id)%thickness(:)
    saturated_storage(:) = soil_db(s_id)%t_sat(:) * thickness(:)
    profile_depth = sum(thickness)

    ! The in-profile survival curve declines linearly from one at the surface to zero
    ! at the actual profile bottom. Using physical depths makes the result independent
    ! of how that profile is divided into numerical layers.
    transfer_weight(:) = 0._rk
    z_top = 0._rk
    if (in_profile > 0._rk) then
        do i = 1, size(lyr)
            z_bottom = z_top + thickness(i)
            survival_top = max(0._rk, 1._rk - z_top / profile_depth)
            survival_bottom = max(0._rk, 1._rk - z_bottom / profile_depth)
            transfer_weight(i) = max(0._rk, survival_top - survival_bottom)
            z_top = z_bottom
        end do
    end if
    weight_sum = sum(transfer_weight)

    carried_down = 0._rk
    if (in_profile > 0._rk .and. weight_sum > tiny(1._rk)) then
        do i = 1, size(lyr)
            assigned_here = in_profile * transfer_weight(i) / weight_sum
            reaching_layer = assigned_here + carried_down

            ! Only saturation deficit limits immediate matrix acceptance. Water that
            ! cannot enter this layer stays in the preferential stream and moves deeper.
            capacity = max(0._rk, saturated_storage(i) - lyr(i)%h)
            accepted_here = min(reaching_layer, capacity)
            lyr(i)%h = min(saturated_storage(i), lyr(i)%h + accepted_here)
            h_received(i) = accepted_here
            carried_down = reaching_layer - accepted_here
        end do
    else
        ! This branch is normally reached only when the whole intake is direct bypass.
        carried_down = in_profile
    end if
    h_bottom = direct_bypass + carried_down

    ! Preferential deposition changes the Richards initial condition, so rebuild psi
    ! before the hydraulic state and Picard variables are initialized.
    if (any(h_received > 0._rk)) then
        call initialize_pressure_head(s_id, lyr(:)%h, thickness, lyr(:)%psi)
    end if

    ! The preferential domain has no storage: every removed pond millimetre must be
    ! present in a layer or leave through the profile bottom within this substep.
    mass_residual = (h_pond_before + profile_storage_before) - &
                  & (h_pond + sum(lyr(:)%h) + h_bottom)
    mass_tolerance = max(pars%h_converg, 100._rk * epsilon(1._rk) * &
                       & max(1._rk, h_pond_before + profile_storage_before))
    if (abs(mass_residual) > mass_tolerance) then
        call loge('Preferential-flow transfer does not conserve water; residual='// &
                & trim(ftoa(mass_residual))//' mm.', date, cell, hour=hr)
    end if
end subroutine apply_preferential_flow

subroutine iterate_profile_balance(date, cell, hr, hr_fracs, dt_hr, s_id, wtable_z, h_inf_pot, h_et0,          &
                                 & kc_b, kc_max, p_raw, few, h_pond, h_de, lyr, h_e_hour, h_inf_hour,            &
                                 & h_preferential_flow_bottom_hour, is_stable                                    )

    character(len=10), intent(in) :: date
    integer, intent(in) :: cell, hr, hr_fracs, s_id
    real(rk), intent(in) :: dt_hr, wtable_z, h_inf_pot, h_et0, kc_b, kc_max, p_raw, few
    type(soil_layer_status), intent(inout) :: lyr(:)
    real(rk), intent(inout) :: h_pond, h_e_hour, h_inf_hour, h_preferential_flow_bottom_hour
    real(rk), intent(in) :: h_de
    logical, intent(out) :: is_stable

    integer :: iteration, damping_attempt_selected
    integer :: stuck_fallback_count
    logical :: has_wt_data, should_refine_early, no_acceptable_candidate, has_aitken_history

    real(rk) :: z_wt
    real(rk) :: global_residual_old, resid_tolerance
    real(rk) :: diff_p, diff_b
    real(rk) :: omega, global_residual_new
    real(rk) :: max_dpsi_raw, max_dpsi_selected
    real(rk) :: h_e_pond, h_e_soil_used, pond_time_frac, h_pond_after_evap, h_pond_0, h_pond_old, h_pond_new, h_pond_mean

    real(rk) :: thickness(size(lyr)), h_res(size(lyr)), k_sat(size(lyr)), z_mid(size(lyr))

    real(rk) :: h_0(size(lyr)), h_old(size(lyr)), h_new(size(lyr)), h_mean(size(lyr))
    real(rk) :: psi_old(size(lyr)), psi_richards(size(lyr)), psi_new(size(lyr))
    real(rk) :: prev_picard_correction(size(lyr))
    real(rk) :: head_old(size(lyr)), head_new(size(lyr))
    real(rk) :: k_old(size(lyr)), k_new(size(lyr))
    real(rk) :: dh_dpsi_old(size(lyr)), dh_dpsi_new(size(lyr))

    real(rk) :: h_t(size(lyr)), h_sink(size(lyr))
    real(rk) :: q_face_old(size(lyr)+1), q_face_new(size(lyr)+1)
    real(rk) :: bal_residual_lyr(size(lyr))
    real(rk) :: diff_h_lyr(size(lyr))
    real(rk) :: h_preferential_flow_received(size(lyr)), h_preferential_flow_bottom

    z_wt = -wtable_z * 1000._rk

    thickness(:) = soil_db(s_id)%thickness(:)
    h_res(:) = soil_db(s_id)%t_res(:) * thickness(:)
    k_sat(:) = soil_db(s_id)%k_sat(:)
    z_mid(:) = soil_db(s_id)%geom%z_mid(:)

    has_wt_data = has_prescribed_wtable(wtable_z)

    ! Preferential flow uses only pond already present at the start of the substep.
    ! Rain or irrigation supplied in h_inf_pot becomes eligible in a later substep.
    call apply_preferential_flow(date, cell, hr, dt_hr, s_id, h_pond, lyr, &
                               & h_preferential_flow_received, h_preferential_flow_bottom)
    lyr(:)%h_preferential_flow_received_24(hr) = lyr(:)%h_preferential_flow_received_24(hr) + &
                                               & h_preferential_flow_received(:)
    h_preferential_flow_bottom_hour = h_preferential_flow_bottom_hour + h_preferential_flow_bottom

    ! Initializes iteration variables
    h_0(:)      = lyr(:)%h
    h_old(:)    = lyr(:)%h
    h_mean(:)   = lyr(:)%h
    psi_old(:)  = lyr(:)%psi
    h_pond_0    = h_pond
    h_pond_old  = h_pond
    h_pond_mean = h_pond

    q_face_old(:) = 0._rk
    prev_picard_correction(:) = 0._rk
    omega = 0._rk
    has_aitken_history = .false.
    stuck_fallback_count = 0

    ! Builds the starting hydraulic state for the first Picard iteration.
    ! Later iterations reuse the state accepted at the end of the previous one.
    call build_hydraulic_state(s_id, psi_old, thickness, k_sat, z_mid, h_old, head_old, k_old, dh_dpsi_old)

    ! Each iteration compares the current state ("_old") with a proposed state based on it ("_richards"),
    ! , and decides on a new state ("_new") that is either the Richards solution or a damped version of it.
    ! The new state can either be:
    !   accepted as the solution for the time-step;
    !   or used as a starting point for the next iteration ("_new" --> "_old").
    Picard: do iteration = 1, max(pars%n_iterations, 1)

        ! Calculates "sinks" (evaporation, transpiration) using the (assumed) average humidity during the time-step
        call update_sinks(date, hr, cell, h_et0, kc_b, kc_max, p_raw, few, s_id, h_inf_pot, &
                        & h_pond_0, h_pond_mean, h_de, h_mean, h_0, h_res, lyr, h_e_pond,   &
                        & h_pond_after_evap, pond_time_frac, h_t, h_e_soil_used, h_sink     )

        ! Evaluates the _old soil state, computing the residual baseline used later to accept or reject updates
        ! Asks: how well does the current state match Darcy's law?
        !   or: If we were to accept the current state as the solution, how big would the imbalance be?
        call evaluate_current_state(dt_hr, h_0, h_old, thickness, z_mid, head_old, k_old, k_sat, h_pond_0,    &
                                  & h_pond_mean, h_inf_pot, h_e_pond, h_pond_after_evap / dt_hr, has_wt_data, &
                                  & z_wt, h_sink, q_face_old, global_residual_old, resid_tolerance            )

        ! Corrects dh/dpsi for the current state to use in the Richards solver
        call correct_dh_dpsi(s_id, psi_old, thickness, q_face_old, h_sink, dh_dpsi_old)

        ! Solves the Richards system, proposing a new state (psi_richards)
        call solve_richards(dt_hr, h_0, h_old, psi_old, thickness, z_mid, k_old, k_sat, dh_dpsi_old,       &
                          & h_pond_mean, h_pond_after_evap / dt_hr, has_wt_data, z_wt, h_sink, psi_richards)

        ! Decides whether to fully accept the new state or to damp it (i.e. progressively blend it with psi_old)
        call damp_richards_solution(dt_hr, s_id, h_0, h_old, psi_old, thickness, z_mid, k_old, k_sat, h_pond_0,               &
                                  & h_pond_mean, h_inf_pot, h_e_pond, h_pond_after_evap / dt_hr, has_wt_data, z_wt,           &
                                  & h_sink, psi_richards, prev_picard_correction, has_aitken_history, global_residual_old,    &
                                  & resid_tolerance, psi_new, h_new, head_new, k_new, dh_dpsi_new, q_face_new,                &
                                  & h_pond_new, bal_residual_lyr, omega, damping_attempt_selected, no_acceptable_candidate,   &
                                  & global_residual_new, max_dpsi_raw, max_dpsi_selected                                      )

        ! Decides whether this is a stable solution for this time-step (if so, leaves the Picard loop)
        call evaluate_stable_state(h_new, h_old, h_pond_new, h_pond_old, global_residual_new, &
                                 & diff_h_lyr, diff_p, diff_b, is_stable                      )
        if (is_stable) then
            exit
        end if

        ! If the simulation stopped progressing towards a solution, might decide to refine the timestep early
        call recognize_stuck_simulation(hr_fracs, no_acceptable_candidate, damping_attempt_selected, global_residual_new, &
                                      & global_residual_old, resid_tolerance, stuck_fallback_count, should_refine_early   )
        if (should_refine_early) then
            exit
        end if

        ! Prepares the next iteration
        h_old(:)      = h_new(:)
        h_pond_old    = h_pond_new
        psi_old(:)    = psi_new(:)
        head_old(:)   = head_new(:)
        k_old(:)      = k_new(:)
        dh_dpsi_old(:)= dh_dpsi_new(:)
        q_face_old(:) = q_face_new(:)
        h_pond_mean   = 0.5_rk * (h_pond_0 + h_pond_new)
        h_mean(:)     = 0.5_rk * (h_0(:)   + h_new(:)  )

    end do Picard

    if (.not. is_stable) then
        if (hr_fracs >= 2**pars%max_hr_splits) then
            ! At the finest allowed split, ensure that the state we carry forward at least preserves the mass balance
            call stabilize_unstable_state(h_0, h_pond_0, h_inf_pot, h_e_pond, h_sink, h_new, &
                                        & q_face_new, h_pond_new, bal_residual_lyr           )
        else
            return
        end if
    end if

    call finalize_substep_state(date, cell, hr, s_id, thickness, h_res, h_new, psi_new, h_pond_new, h_e_pond, &
                              & h_e_soil_used, q_face_new, h_t, lyr, h_pond, h_e_hour, h_inf_hour             )

end subroutine iterate_profile_balance

pure logical function has_prescribed_wtable(wtable_z)
    real(rk), intent(in) :: wtable_z

    ! The no-groundwater sentinel used by standalone/interoperability code is 9999 m.
    ! Any other finite depth is interpreted as a prescribed groundwater level.
    has_prescribed_wtable = (wtable_z < max_prescribed_wtable_depth_m)
end function has_prescribed_wtable

! Makes sure that the selected state, even if unstable, does not violate total mass balance.
subroutine stabilize_unstable_state(h_0, h_pond_0, h_inf_pot, h_e_pond, h_sink,        &
                                  & h_new, q_face_new, h_pond_new, balance_residual_lyr)

    real(rk), intent(in) :: h_0(:), h_sink(:), h_new(:), h_pond_0, h_inf_pot, h_e_pond
    real(rk), intent(inout) :: q_face_new(:), h_pond_new
    real(rk), intent(out) :: balance_residual_lyr(:)

    real(rk) :: bottom_out, h_pond_required, mass_residual
    real(rk) :: q_top_closed, sink_total, soil_change

    soil_change = sum(h_new(:) - h_0(:))
    sink_total = sum(h_sink(:)) + h_e_pond
    bottom_out = q_face_new(size(q_face_new))
    mass_residual = (soil_change + h_pond_new - h_pond_0) - (h_inf_pot - sink_total - bottom_out)

    ! Tries to fix the balance by adding/subtracting water to pond
    h_pond_required = h_pond_new - mass_residual
    if (h_pond_required >= 0._rk) then
        h_pond_new = h_pond_required
        q_top_closed = h_pond_0 + h_inf_pot - h_e_pond - h_pond_new
        q_face_new(1) = max(0._rk, q_top_closed)
    else
        ! If closing via pond would require negative water depth, keep pond at zero and act on the bottom flux.
        h_pond_new = 0._rk
        q_face_new(1) = max(0._rk, h_pond_0 + h_inf_pot - h_e_pond)
        q_face_new(size(q_face_new)) = bottom_out + h_pond_required
    end if

    call compute_layer_balance_residuals(h_0, h_new, h_sink, q_face_new, balance_residual_lyr)

end subroutine stabilize_unstable_state

subroutine update_sinks(date, hr, cell, h_et0, kc_b, kc_max, p_raw, few, s_id, h_inf_pot,            &
                                   & h_pond_0, h_pond_mean, h_de, h_eval, h_0, h_res, lyr, h_e_pond, &
                                   & h_pond_after_evap, pond_time_frac, h_t, h_e_soil, h_sink        )

    character(len=10), intent(in) :: date
    integer, intent(in) :: hr, cell
    integer, intent(in) :: s_id
    real(rk), intent(in) :: h_et0, kc_b, kc_max, p_raw, few
    real(rk), intent(in) :: h_inf_pot, h_pond_0, h_pond_mean, h_de, h_eval(:), h_0(:), h_res(:)
    type(soil_layer_status), intent(in) :: lyr(:)
    real(rk), intent(out) :: h_e_pond, h_pond_after_evap, pond_time_frac
    real(rk), intent(out) :: h_t(:), h_e_soil, h_sink(:)

    integer :: i
    real(rk) :: k_stress, h_de_eval, sink_allowed, sink_scale

    ! --- Evaporation ---
    call update_pond_evap(h_pond_0, h_pond_mean, h_et0, kc_b, kc_max, few, h_e_pond, h_pond_after_evap, pond_time_frac)

    ! Infiltration joins the residual pond storage only after pond evaporation has been accounted for (to not overestimate evaporation)
    ! We let Richards decide whether to infiltrate it fully or partially, without having to switch between two different regimes (i.e. infiltration with or without ponding)
    h_pond_after_evap = max(0._rk, h_pond_0 + h_inf_pot - h_e_pond)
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
        call loge("potential evapotranspiration exceeds available water in at least one layer.", date, cell, hour=hr)

        do i = 1, size(h_sink)
            sink_allowed = max(0._rk, h_0(i) - h_res(i))
            if (h_sink(i) <= sink_allowed) cycle

            sink_scale = sink_allowed / max(h_sink(i), tiny(1._rk))
            h_t(i) = h_t(i) * sink_scale
            if (i == 1) h_e_soil = h_e_soil * sink_scale
            h_sink(i) = sink_allowed
        end do
    end if

end subroutine update_sinks

subroutine evaluate_stable_state(h_new, h_old, h_pond_new, h_pond_old, global_residual, &
                               & diff_h_lyr, diff_p, diff_b, is_stable                  )
    real(rk), intent(in) :: h_new(:), h_old(:), h_pond_new, h_pond_old
    real(rk), intent(in) :: global_residual
    real(rk), intent(out) :: diff_h_lyr(:), diff_p, diff_b
    logical, intent(out) :: is_stable

    diff_h_lyr(:) = abs(h_new - h_old)
    diff_p = abs(h_pond_new - h_pond_old)
    diff_b = global_residual

    is_stable = max(maxval(diff_h_lyr), max(diff_p, diff_b)) <= pars%h_converg

end subroutine evaluate_stable_state

subroutine finalize_substep_state(date, cell, hr, s_id, thickness, h_res, h_new, psi_new, h_pond_new, h_e_pond, &
                                & h_e_soil_used, q_face_new, h_t, lyr, h_pond, h_e_hour, h_inf_hour             )
    character(len=10), intent(in) :: date
    integer, intent(in) :: cell, hr, s_id
    real(rk), intent(in) :: thickness(:), h_res(:), h_pond_new, h_e_pond, h_e_soil_used
    real(rk), intent(in) :: h_t(:), q_face_new(:)
    real(rk), intent(inout) :: h_new(:), psi_new(:), h_pond, h_e_hour, h_inf_hour
    type(soil_layer_status), intent(inout) :: lyr(:)

    logical :: is_below_res(size(h_new))
    real(rk) :: psi_fix(size(h_new))
    integer :: i, bad_lyr

    ! Looks for bad layers whose h is below residual; if any, bring them back to h_res (shouldn't really trigger in normal simulations though)
    is_below_res(:) = h_new(:) < h_res(:) - pars%h_converg
    if (any(is_below_res)) then
        bad_lyr = findloc(is_below_res, .true., dim=1)
        if (bad_lyr /= 0) then
            call logw("Layer moisture below residual after Richards step: h="// &
                     & ftop(h_new(bad_lyr))//" res="//ftop(h_res(bad_lyr)), date, cell, bad_lyr, hr)
        end if

        h_new(:) = max(h_new(:), h_res(:))
        call initialize_pressure_head(s_id, h_new, thickness, psi_fix) ! Rebuilds psi so that it is consistent with the new h
        where (is_below_res)
            psi_new(:) = psi_fix(:)
        end where
    end if

    h_pond = h_pond_new
    lyr(:)%h = h_new
    lyr(:)%psi = psi_new

    h_e_hour = h_e_hour + (h_e_pond + h_e_soil_used)
    h_inf_hour = h_inf_hour + q_face_new(1)
    lyr(:)%h_t_24(hr) = lyr(:)%h_t_24(hr) + h_t(:)
    do i = 1, size(h_new)
        lyr(i)%h_perc_24(hr) = lyr(i)%h_perc_24(hr) + q_face_new(i + 1)
    end do

end subroutine finalize_substep_state

subroutine update_evap_depletion(h_de, s_id, h_e_24, h_inf_24, h_preferential_flow_received_24, &
                               & h_t_24, h_perc_24                                               )
    real(rk), intent(inout) :: h_de
    integer, intent(in) :: s_id
    real(rk), intent(in) :: h_e_24(24), h_inf_24(24), h_preferential_flow_received_24(24)
    real(rk), intent(in) :: h_t_24(24), h_perc_24(24)
    real(rk) :: h_perc_out

    h_perc_out = sum(max(h_perc_24, 0._rk))
    ! Matrix infiltration and preferential deposition into the evaporative layer
    ! both replenish its depletion; preferential water bypassing layer 1 does not.
    h_de = h_de + sum(h_e_24) + sum(h_t_24) + h_perc_out - &
         & sum(h_inf_24) - sum(h_preferential_flow_received_24)
    h_de = min(soil_db(s_id)%tew, max(0._rk, h_de))
end subroutine update_evap_depletion

! Tracks the progress made in this iteration; if the simulation doesn't progress for more than two iterations in a row, suggests early timestep refinement
subroutine recognize_stuck_simulation(hr_fracs, no_acceptable_candidate, damping_attempt_selected, selected_balance_norm, &
                                    & global_residual_old, resid_tolerance, stuck_in_a_row, should_refine_early           )
    integer, intent(in) :: hr_fracs, damping_attempt_selected
    logical, intent(in) :: no_acceptable_candidate
    real(rk), intent(in) :: selected_balance_norm, global_residual_old, resid_tolerance
    integer, intent(inout) :: stuck_in_a_row
    logical, intent(out) :: should_refine_early

    real(rk) :: residual_ratio
    logical :: is_stuck, has_clear_progress

    should_refine_early = .false.

    if (hr_fracs >= 2**pars%max_hr_splits) return

    residual_ratio = selected_balance_norm / max(global_residual_old, tiny(1._rk))
    has_clear_progress = (residual_ratio < 0.95_rk)
    is_stuck = no_acceptable_candidate .and. damping_attempt_selected >= max(1, pars%max_line_search_attempts - 1) .and. &
                      & (selected_balance_norm > global_residual_old + resid_tolerance .or. residual_ratio >= 0.999_rk)

    if (is_stuck) then
        stuck_in_a_row = stuck_in_a_row + 1
    else if (has_clear_progress) then
        stuck_in_a_row = 0
    else if (.not. no_acceptable_candidate) then
        stuck_in_a_row = max(0, stuck_in_a_row - 1)
    end if

    if (stuck_in_a_row < 2) return

    should_refine_early = .true.
end subroutine recognize_stuck_simulation

end module mod_solve_balance
