module mod_solve_balance
use mod_databases, only: soil_db, crop_db, irr_db, van_genuchten_params
use mod_soil, only: soil_layer_status, lyr_depth_mm, initialize_pressure_head_from_storage
use mod_settings, only: pars, arg, opts, is_control_cell
use mod_utility, only: rk, positive, no_value, itop, ftop, proportion, pause_and_stop
use mod_logger, only: loge, logw, logi
use mod_et, only: distribute_et, evaporate, get_wet_fraction, &
                & get_exposed_fraction, adjust_p, get_kc_max, calculate_stress
use mod_runoff, only: get_cn, get_runoff, calc_interception
use mod_percolation, only: build_hydraulic_state_from_psi, build_percolation_fluxes_from_state, solve_richards_picard_step, &
                          capillary_rise, distribute_cap_rise
use mod_spacetime, only: to_hourly_et0, to_hourly_rain
use mod_output, only: print_iterations_log, print_failure_tracker
use mod_decision_tables, only: consult_decision_table
implicit none
private
public :: solve_cell_balance

contains

! solves soil balance for a single cell in a single day
subroutine solve_cell_balance(h_rain, h_et0, dlh,                        &!<--weather
                            & c_id, kc_b, lai, cn_pheno, root_z,         &!<--crop
                            & s_id, h_pond, fw, fe, lyr,                 &!<--soil
                            & h_e_24, h_inf_24, h_runoff,                &!<--fluxes (actually some other fluxes are in "lyr" todo: eventually clean up)
                            & slope, irr_method, cell_area, wtable_z,    &!<--cell info
                            & h_irr, date, cell, kc_max, p_raw, dtbl_args)!<--other

    character(len=10), intent(in) :: date
    real(rk), intent(in) :: h_rain, h_et0, kc_b, lai, slope, cn_pheno, kc_max, fe, dtbl_args(:), cell_area, root_z, wtable_z, dlh
    integer, intent(in) :: c_id, s_id, irr_method, cell
    real(rk), intent(inout) :: h_pond, fw, p_raw, h_irr
    type(soil_layer_status), intent(inout) :: lyr(:)
    real(rk), dimension(24), intent(inout) :: h_inf_24, h_e_24
    real(rk), intent(out) :: h_runoff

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
    h_rain_ground = h_rain - h_intercept * proportion(h_rain, h_irr)
    h_irr_ground = merge(h_irr_above - h_intercept * proportion(h_irr_above, h_rain), h_irr_ground, h_irr_ground==0._rk)

    ! drains ponding (partially or completely) in 2 scenarios:
    !   1. the decision table requested it (i.e. farmer action)
    !   2. the pond exceeds a maximum height (e.g. 20 mm)(max is reduced according to slope)
    if (h_pond > 0) then
        call drain_pond(slope, cell_area, h_pond, h_surf_drain,                              &!<--actual input/outputs
                       & dtbl_args, cell, date, c_id, s_id, irr_method, lyr(:)%et_frac, p_raw)!<--needed for consult_decision_table()
        call relax_pressure_after_pond_drain(s_id, h_surf_drain, lyr)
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

    integer :: hr_fracs, step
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

    try_fr: do hr_fracs = 1, pars%max_hr_frac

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

        do step = 1, hr_fracs
            call iterate_profile_balance(hr, dt_hr,                              &
                                               & h_surf_net*dt_hr, h_et0*dt_hr,  &
                                               & s_id, date, cell, kc_b, kc_max, &
                                               & p_raw, few, wtable_z, h_pond,   &
                                               & lyr(:), h_e, h_inf, is_stable,  &
                                               & hr_fracs == pars%max_hr_frac)

            if (.not. is_stable) then
                if (hr_fracs < pars%max_hr_frac) then
                    stable_all = .false.
                    cycle try_fr
                else
                    unstable_flag = .true.
                end if
            end if
        end do

        if (stable_all) exit try_fr
    end do try_fr

    if (unstable_flag) then
        call logw("soil moisture didn't reach stable state after"//itop(pars%n_iterations)//"iterations performed at a"//&
                 &ftop(60._rk/real(pars%max_hr_frac,rk))//"minutes time-step.", date, cell, hour=hr)
    end if

end subroutine solve_profile_balance

subroutine iterate_profile_balance(hr, dt_hr, h_surf_net, h_et0,               &
                                        & s_id, date, cell, kc_b, kc_max, p_raw, few, &
                                        & wtable_z, h_pond, lyr,                      &
                                        & h_e_hour, h_inf_hour, is_stable, track_failure)

    integer, intent(in) :: hr, s_id, cell
    real(rk), intent(in) :: dt_hr, h_surf_net, h_et0, kc_b, kc_max, p_raw, few, wtable_z
    character(len=10), intent(in) :: date
    real(rk), intent(inout) :: h_pond
    type(soil_layer_status), intent(inout) :: lyr(:)
    real(rk), intent(inout) :: h_e_hour, h_inf_hour
    logical, intent(out) :: is_stable
    logical, intent(in) :: track_failure

    integer :: i, iteration, iter_last, nly
    real(rk) :: wtable_mm, z_wt, z_bot_face
    real(rk) :: h_e_pond, h_e_soil, h_inf_rain, h_inf_rain0, h_inf_rain_iter, h_inf_pond, k_stress
    real(rk) :: diff_h, diff_p, diff_q
    real(rk) :: q_top_new, q_top_old, h_inf
    logical :: use_head_bottom

    real(rk) :: thickness(size(lyr)), h_sat(size(lyr)), h_res(size(lyr)), k_sat(size(lyr))
    real(rk) :: top_mm(size(lyr)), bot_mm(size(lyr)), z_mid(size(lyr))

    real(rk) :: h0(size(lyr)), h_old(size(lyr)), h_new(size(lyr))
    real(rk) :: psi0(size(lyr)), psi_old(size(lyr)), psi_new(size(lyr)), psi_fix(size(lyr))
    real(rk) :: head_old(size(lyr)), head_new(size(lyr))
    real(rk) :: k_old(size(lyr)), k_new(size(lyr))
    real(rk) :: cap_old(size(lyr))
    real(rk) :: h_iter(size(lyr)), h_t(size(lyr)), h_source(size(lyr)), h_source_iter(size(lyr))
    real(rk) :: q_out_new(size(lyr)), q_out_old(size(lyr)), q_out_step(size(lyr))
    real(rk) :: diff_h_lyr(size(lyr)), diff_q_lyr(size(lyr))

    real(rk) :: h_pond0, h_pond_old, h_pond_new, h_pond_mean, h_pond_bc
    real(rk) :: over, reduc
    real(rk) :: pond_time_frac, h_pond_after_evap
    logical :: is_below_res(size(lyr)), layer1_corrected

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

    ! If pond exists at the start of the substep, all incoming surface water joins the pond.
    ! Otherwise, let the first layer take up at most its immediate saturation deficit and
    ! route the excess to ponding, as in the original bucket-style surface partition.
    if (h_pond > 0._rk) then
        h_pond = h_pond + h_surf_net
        h_inf_rain0 = 0._rk
    else
        h_inf_rain0 = min(max(0._rk, h_surf_net), max(0._rk, h_sat(1) - lyr(1)%h))
        h_pond = max(0._rk, h_pond + (h_surf_net - h_inf_rain0))
    end if

    ! Initializes iteration variables
    h0(:)      = lyr(:)%h
    h_old(:)   = lyr(:)%h
    psi0(:)    = lyr(:)%psi
    psi_old(:) = lyr(:)%psi

    h_pond0    = h_pond
    h_pond_old = h_pond
    h_pond_mean = h_pond

    q_top_old    = 0._rk
    q_out_old(:) = 0._rk
    h_source(:)  = lyr(:)%h_capil_24(hr) * dt_hr
    h_inf_rain_iter = h_inf_rain0

    is_stable = .false.
    iter_last = 0

    do iteration = 1, max(pars%n_iterations, 1)
        iter_last = iteration

        h_inf_rain = h_inf_rain_iter
        h_source_iter(:) = h_source(:)
        h_source_iter(1) = h_source_iter(1) + h_inf_rain
        ! ---------------- Current hydraulic state from psi ----------------

        call build_hydraulic_state_from_psi(s_id, psi_old, thickness, k_sat, z_mid, &
                                          & h_iter, head_old, k_old, cap_old)

        ! ---------------- Infiltration / evaporation (surface + first layer) ----------------

        call update_pond_evap(h_pond0, h_pond_mean, h_et0, kc_b, kc_max, few, &
                            & h_e_pond, h_pond_after_evap, pond_time_frac)

        h_pond_bc = h_pond_after_evap
        h_e_soil = (1._rk - pond_time_frac) * evaporate(kc_b, h0(1), few, s_id, kc_max, h_et0)

        ! ---------------- Transpiration ----------------

        do i = 1, nly
            if (lyr(i)%k_expl > 0._rk) then
                k_stress = calculate_stress(h0(i), lyr(i)%k_expl, s_id, i, p_raw)
                h_t(i) = h_et0 * lyr(i)%et_frac * k_stress * kc_b
            else
                h_t(i) = 0._rk
            end if
        end do

        ! ---------------- One implicit Picard step in psi ----------------

        call solve_richards_picard_step(dt_hr, h0, h_iter, psi_old, thickness, z_mid, &
                                      & h_res,                                         &
                                      & k_old, cap_old, h_pond_bc, use_head_bottom,    &
                                      & z_wt, h_e_soil, h_t, h_source_iter, psi_new)

        ! Rebuild state at the new iterate
        call build_hydraulic_state_from_psi(s_id, psi_new, thickness, k_sat, z_mid, &
                                          & h_new, head_new, k_new, cap_old)

        call build_percolation_fluxes_from_state(thickness, z_mid, head_new, k_new, &
                                               & h_pond_bc, use_head_bottom, z_wt,   &
                                               & q_top_new, q_out_new)

        ! Surface reservoir bookkeeping.
        ! If this iterate tries to infiltrate more than the available pond storage,
        ! limit it here; the outer iteration on h_pond_mean then reconciles the boundary.
        if (q_top_new > 0._rk .and. q_top_new * dt_hr > h_pond_after_evap) then
            q_top_new = h_pond_after_evap / dt_hr
        end if

        h_inf_pond = max(0._rk, q_top_new) * dt_hr
        h_inf      = h_inf_rain + h_inf_pond
        h_pond_new = max(0._rk, h_pond_after_evap - q_top_new * dt_hr)

        ! If the first layer rises above saturation, roll the excess back to the pond.
        ! Prefer undoing pond infiltration first, which keeps the Richards top boundary
        ! from artificially driving very large surface-to-soil fluxes.
        layer1_corrected = .false.
        over = h_new(1) - h_sat(1)
        if (over > 0._rk) then
            reduc = min(over, h_inf_pond)
            if (reduc > 0._rk) then
                h_inf_pond = h_inf_pond - reduc
                h_pond_new = h_pond_new + reduc
                h_new(1) = h_new(1) - reduc
                q_top_new = h_inf_pond / dt_hr
                layer1_corrected = .true.
            end if

            over = h_new(1) - h_sat(1)
            if (over > 0._rk) then
                reduc = min(over, h_inf_rain)
                if (reduc > 0._rk) then
                    h_inf_rain = h_inf_rain - reduc
                    h_pond_new = h_pond_new + reduc
                    h_new(1) = h_new(1) - reduc
                    layer1_corrected = .true.
                end if
            end if

            over = h_new(1) - h_sat(1)
            if (over > 0._rk) then
                h_pond_new = h_pond_new + over
                h_new(1) = h_sat(1)
                layer1_corrected = .true.
            end if
        end if

        if (layer1_corrected) then
            ! The manual storage rollback above changes layer-1 mass outside the
            ! Richards solve. Rebuild psi/head/fluxes from the corrected storage so
            ! the next Picard iteration starts from a self-consistent state.
            call initialize_pressure_head_from_storage(s_id, h_new(1:1), thickness(1:1), psi_fix(1:1))
            psi_new(1) = psi_fix(1)

            call build_hydraulic_state_from_psi(s_id, psi_new, thickness, k_sat, z_mid, &
                                              & h_new, head_new, k_new, cap_old)

            call build_percolation_fluxes_from_state(thickness, z_mid, head_new, k_new, &
                                                   & h_pond_bc, use_head_bottom, z_wt,   &
                                                   & q_top_new, q_out_new)

            if (q_top_new > 0._rk .and. q_top_new * dt_hr > h_pond_after_evap) then
                q_top_new = h_pond_after_evap / dt_hr
            end if

            h_inf_pond = max(0._rk, q_top_new) * dt_hr
            h_inf      = h_inf_rain + h_inf_pond
            h_pond_new = max(0._rk, h_pond_after_evap - q_top_new * dt_hr)
        end if

        h_inf = h_inf_rain + h_inf_pond

        q_out_step(:) = q_out_new(:) * dt_hr
        q_out_step(1) = max(0._rk, q_out_step(1))

        if (is_control_cell(cell)) then
            call print_iterations_log(iteration, cell, h_new, h_old, h0, q_out_step, h_t, &
                                    & h_e_pond + h_e_soil, h_inf_pond, h_inf_rain, date)
        end if

        diff_h_lyr(:) = abs(h_new(:) - h_old(:))
        diff_q_lyr(:) = dt_hr * abs(q_out_new(:) - q_out_old(:))
        diff_q_lyr(1) = max(diff_q_lyr(1), dt_hr * abs(q_top_new - q_top_old))

        diff_h   = maxval(diff_h_lyr(:))
        diff_p   = abs(h_pond_new - h_pond_old)
        diff_q   = maxval(diff_q_lyr(:))

        ! Raw pressure-head changes are not a robust convergence metric here:
        ! in unsaturated conditions large psi updates can correspond to tiny
        ! storage changes, while in saturated conditions psi can carry pressure
        ! memory without changing h. Use storage/flux/pond consistency instead.
        if (max(diff_h, max(diff_p, diff_q)) <= pars%h_converg .and. &
            all(h_new(:) >= h_res(:) - pars%h_converg)) then
            is_stable = .true.
            exit
        end if

        ! prepare next iteration
        h_old(:)     = h_new(:)
        psi_old(:)   = psi_new(:)
        h_inf_rain_iter = h_inf_rain
        h_pond_old   = h_pond_new
        h_pond_mean  = 0.5_rk * (h_pond_after_evap + h_pond_new)
        q_top_old    = q_top_new
        q_out_old(:) = q_out_new(:)

    end do

    if (track_failure .and. .not. is_stable) then
        call print_failure_tracker(hr, iter_last, cell, diff_h_lyr, diff_p, diff_q_lyr, pars%h_converg, date)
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

    h_e_hour             = h_e_hour           + (h_e_pond + h_e_soil)
    h_inf_hour           = h_inf_hour         + h_inf
    lyr(:)%h_t_24(hr)    = lyr(:)%h_t_24(hr)    + h_t(:)
    lyr(:)%h_perc_24(hr) = lyr(:)%h_perc_24(hr) + q_out_step(:)

end subroutine iterate_profile_balance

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

subroutine relax_pressure_after_pond_drain(s_id, h_drain, lyr)
    integer, intent(in) :: s_id
    real(rk), intent(in) :: h_drain
    type(soil_layer_status), intent(inout) :: lyr(:)
    integer :: i
    real(rk) :: thickness(size(lyr)), psi_reset(size(lyr))

    if (h_drain <= 0._rk) return

    do i = 1, size(lyr)
        thickness(i) = soil_db(s_id)%thickness(i)
    end do

    ! A management drain removes the external surface head immediately.
    ! Re-project psi from the actual stored water so the next Richards step
    ! starts from a storage-consistent state rather than carrying leftover
    ! positive pressure memory from the pre-drain pond.
    call initialize_pressure_head_from_storage(s_id, lyr(:)%h, thickness, psi_reset)
    lyr(:)%psi = psi_reset(:)
end subroutine relax_pressure_after_pond_drain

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
