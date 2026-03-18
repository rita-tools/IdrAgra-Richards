module mod_solve_balance
use mod_databases, only: soil_db, crop_db, irr_db, van_genuchten_params
use mod_soil, only: soil_layer_status, lyr_depth_mm
use mod_settings, only: pars, arg, opts, is_control_cell
use mod_utility, only: rk, positive, no_value, itop, ftop, proportion, pause_and_stop
use mod_logger, only: loge, logw, logi
use mod_et, only: distribute_et, evaporate, get_wet_fraction, &
                & get_exposed_fraction, adjust_p, get_kc_max, calculate_stress
use mod_runoff, only: get_cn, get_runoff, calc_interception
use mod_percolation, only: percolate, capillary_rise, distribute_cap_rise, build_percolation_fluxes, cap_percolation_fluxes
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
    else
        h_surf_drain = 0._rk
    end if

    ! Calculates runoff from rain and/or irrigation*
    is_a_dry_but_closed_paddy = .false. ! future: implement this logic (how? needs a lot of info that we don't track). Most commonly, it can happen in the case of AWD.
    if (h_pond > 0._rk .or. is_a_dry_but_closed_paddy) then
        h_runoff = 0._rk ! no runoff when there is ponding already
    else
        cn = get_cn(s_id, c_id, slope, lyr(1)%h_, cn_pheno)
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
                                       & h_surf_net, h_et0,                            &
                                       & kc_b, kc_max, p_raw, few, wtable_z,           &
                                       & h_pond, lyr,                                   &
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
    real(rk) :: h_backup(size(lyr)), pond_backup

    ! backups (restore when retrying with finer fr)
    h_backup(:) = lyr(:)%h_
    pond_backup = h_pond

    ! hour outputs
    lyr(:)%h_t_24(hr)    = 0._rk
    lyr(:)%h_perc_24(hr) = 0._rk
    h_e   = 0._rk
    h_inf = 0._rk

    unstable_flag = .false.

    try_fr: do hr_fracs = 1, pars%max_hr_frac

        ! restore start-of-hour state for this attempt
        lyr(:)%h_ = h_backup(:)
        h_pond = pond_backup

        lyr(:)%h_t_24(hr)    = 0._rk
        lyr(:)%h_perc_24(hr) = 0._rk
        h_e   = 0._rk
        h_inf = 0._rk

        dt_hr = 1._rk / real(hr_fracs, rk)
        stable_all = .true.

        do step = 1, hr_fracs
            call iterate_profile_balance(hr, dt_hr,                              &
                                               & h_surf_net*dt_hr, h_et0*dt_hr,          &
                                               & s_id, date, cell, kc_b, kc_max, p_raw, few, &
                                               & wtable_z, h_pond, lyr(:),               &
                                               & h_e, h_inf, is_stable)

            if (.not. is_stable) then
                if (hr_fracs < pars%max_hr_frac) then
                    stable_all = .false.
                    cycle try_fr
                else
                    unstable_flag = .true. ! Notes that convergence was not reached but keeps going at max precision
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
                                        & h_e_hour, h_inf_hour, is_stable)

    integer, intent(in) :: hr, s_id, cell
    real(rk), intent(in) :: dt_hr, h_surf_net, h_et0, kc_b, kc_max, p_raw, few, wtable_z
    character(len=10), intent(in) :: date
    real(rk), intent(inout) :: h_pond
    type(soil_layer_status), intent(inout) :: lyr(:)
    real(rk), intent(inout) :: h_e_hour, h_inf_hour
    logical, intent(out) :: is_stable

    integer :: i, iteration, nly
    real(rk) :: wtable_mm, z_wt
    real(rk) :: h_inf_rain, h_inf_pond, h_inf_pond_old, h_e_pond, h_e_soil, k_stress
    logical :: is_submerged(size(lyr)), is_sat(size(lyr))

    real(rk) :: thickness(size(lyr)), h_sat(size(lyr)), h_res(size(lyr)), k_sat(size(lyr))
    real(rk) :: top_mm(size(lyr)), bot_mm(size(lyr)), z_eff(size(lyr)), mm_to_face(size(lyr))

    real(rk) :: h0(size(lyr)), h_old(size(lyr)), h_new(size(lyr)), h_mean(size(lyr))
    real(rk) :: h_pond0,       h_pond_old,       h_pond_new,       h_pond_mean, pond_time_frac, h_pond_after_evap

    real(rk) :: h_t(size(lyr)), h_e, h_inf
    real(rk) :: q_out_new(size(lyr)), q_out_old(size(lyr))
    real(rk) :: over, reduc
    real(rk) :: diff_h, diff_p, diff_q
    real(rk) :: last_diff_h(size(lyr)), last_diff_q(size(lyr)), last_diff_p

    nly = size(lyr)
    wtable_mm = wtable_z * 1000._rk
    z_wt = -wtable_mm
    is_submerged(:) = .false.

    ! precompute geometry and bounds
    do i = 1, nly
        thickness(i) = soil_db(s_id)%thickness(i)
        h_sat(i) = soil_db(s_id)%t_sat(i) * thickness(i)
        h_res(i) = soil_db(s_id)%t_res(i) * thickness(i)
        k_sat(i) = soil_db(s_id)%k_sat(i)

        top_mm(i) = lyr_depth_mm(s_id, i, "top")
        bot_mm(i) = lyr_depth_mm(s_id, i, "bottom")

        ! water table is within the layer
        if (wtable_mm > top_mm(i) .and. wtable_mm < bot_mm(i)) then
            mm_to_face(i) = 0.5_rk * (wtable_mm - top_mm(i))
        else
            mm_to_face(i) = 0.5_rk * (bot_mm(i) - top_mm(i))
        end if

        ! layer is below water table
        if (wtable_mm < top_mm(i)) then
            is_submerged(i) = .true.
        end if
    end do

    ! hydraulic head is calculated at each layer's midpont; if the water table is within the layer, uses the midpoint of the unsaturated part
    z_eff(:) = -0.5_rk * (top_mm(:) + min(bot_mm(:), max(top_mm(:), wtable_mm)))

    ! If pond exists at start of substep, rain/irr goes to pond
    if (h_pond > 0._rk) then
        h_pond = h_pond + h_surf_net
        h_inf_rain = 0._rk
    else
        h_inf_rain = min(h_surf_net, max(0._rk, h_sat(1) - lyr(1)%h_))
        h_pond = h_pond + (h_surf_net - h_inf_rain)
    end if

    ! Initializes iteration variables
    h0(:)     = lyr(:)%h_
    h_old(:)  = lyr(:)%h_
    h_mean(:) = lyr(:)%h_
    h_pond0     = h_pond
    h_pond_old  = h_pond
    h_pond_mean = h_pond

    h_inf_pond_old = 0._rk
    q_out_old(:) = 0._rk

    call build_saturated_mask(h_mean, h_sat, is_submerged, pars%h_sat_tol, h_pond_mean, is_sat)

    if (all(is_sat(1:min(nly, findloc(is_submerged, .true., dim=1)-1)))) then
        call logi("All layers are saturated!", date, cell, hour=hr)
    end if

    is_stable = .false.
    last_diff_h(:) = 0._rk
    last_diff_q(:) = 0._rk
    last_diff_p = 0._rk
    do iteration = 1, max(pars%n_iterations, 1) ! max(...,1) prevents "may be used uninitialized" warnings during compilation

        ! ---------------- Infiltration, evaporation (first layer only) ----------------

        call update_pond_evap(h_pond0, h_pond_mean, h_et0, kc_b, kc_max, few, &
                            & h_e_pond, h_pond_after_evap, pond_time_frac)

        h_e_soil = (1._rk - pond_time_frac) * evaporate(kc_b, h_mean(1), few, s_id, kc_max, h_et0)
        h_e = h_e_pond + h_e_soil

        ! ---------------- Transpiration ----------------

        do i = 1, nly
            if (lyr(i)%k_expl > 0._rk) then
                k_stress = calculate_stress(h_mean(i), lyr(i)%k_expl, s_id, i, p_raw)
                h_t(i) = h_et0 * lyr(i)%et_frac * k_stress * kc_b
            else
                h_t(i) = 0._rk
            end if
        end do

        ! ---------------- Percolation ----------------

        call build_percolation_fluxes(s_id, h_mean, thickness, k_sat, z_eff, mm_to_face, &
                            & is_submerged, is_sat, z_wt, h_pond_mean, h_inf_pond, q_out_new)

        h_inf_pond  = h_inf_pond  * dt_hr
        q_out_new(:) = q_out_new(:) * dt_hr

        h_inf_pond = min(h_inf_pond, h_pond_after_evap)
        call cap_percolation_fluxes(q_out_new, h_mean, h_res, h_sat, h0, h_t, lyr(:)%h_capil_24(hr)*dt_hr)

        h_inf_pond  = (1._rk - pars%q_relax) * h_inf_pond_old + pars%q_relax * h_inf_pond
        q_out_new(:) = (1._rk - pars%q_relax) * q_out_old(:)   + pars%q_relax * q_out_new(:)

        h_inf_pond = min(h_inf_pond, h_pond_after_evap)
        call cap_percolation_fluxes(q_out_new, h_mean, h_res, h_sat, h0, h_t, lyr(:)%h_capil_24(hr)*dt_hr)

        ! ---------------- update all layers (Jacobi) ----------------
        h_inf = h_inf_rain + h_inf_pond
        h_pond_new = max(0._rk, h_pond_after_evap - h_inf_pond)

        h_new(1)     = h0(1)     + h_inf - h_e_soil   - h_t(1)     - q_out_new(1)     + lyr(1)%h_capil_24(hr)*dt_hr
        h_new(2:nly) = h0(2:nly) + q_out_new(1:nly-1) - h_t(2:nly) - q_out_new(2:nly) + lyr(2:nly)%h_capil_24(hr)*dt_hr

        ! If the first layer is above saturation (can happen due to SCS CN method), fixes this by reducing infiltration (eccess goes to pond)
        over = h_new(1) - h_sat(1)
        if (over > 0._rk) then
            reduc = min(over, max(0._rk, h_inf))
            h_inf      = h_inf - reduc
            h_pond_new = h_pond_new + reduc
            h_new(1)   = h_new(1) - reduc

            over = h_new(1) - h_sat(1)
            if (over > 0._rk) then
                h_pond_new = h_pond_new + over
                h_new(1) = h_sat(1)
            end if
        end if

        if (is_control_cell(cell)) then
            call print_iterations_log(iteration, cell, h_new, h_old, h0, q_out_new, h_t, h_e, h_inf_pond, h_inf_rain, date)
        end if

        last_diff_h(:) = abs(h_new(:) - h_old(:))
        last_diff_p    = abs(h_pond_new - h_pond_old)
        last_diff_q(:) = abs(q_out_new(:) - q_out_old(:))
        diff_h = maxval(last_diff_h(:))
        diff_p = last_diff_p
        diff_q = max(maxval(last_diff_q(:)), abs(h_inf_pond - h_inf_pond_old))
        ! Accepts the solution if:
        ! 1. converged (no layer humidity, pond height or percolation flux changes more than h_converg since last iteration)
        ! 2. all layers are within bounds (between residual and saturation humidity)
        if (max(diff_h, diff_p, diff_q) <= pars%h_converg .and. &
            all(h_new(:) >= h_res(:) - pars%h_converg)    .and. &
            all(h_new(:) <= h_sat(:) + pars%h_converg)    ) then
            is_stable = .true.
            exit
        end if

        ! Else: prepares the next iteration
        h_mean(:) = (h_old(:) + h_new(:)) / 2._rk
        h_pond_mean = (h_pond_old + h_pond_new) / 2._rk

        h_old(:) = h_new(:)
        h_pond_old = h_pond_new
        h_inf_pond_old = h_inf_pond
        q_out_old(:) = q_out_new(:)

    end do

    if (.not. is_stable .and. is_control_cell(cell) .and. dt_hr == 1._rk / real(pars%max_hr_frac)) then
        call print_failure_tracker(hr, pars%n_iterations, cell, last_diff_h(:), &
                                 & last_diff_p, last_diff_q(:), &
                                 & pars%h_converg, date)
    end if

    ! ---------------- Solution (or max iterations) reached: commit + accumulate outputs for this substep ----------------

    h_pond = h_pond_new

    ! Makes sure all layer humidities are within bounds
    if (any((h_new(:) < h_res(:)) .or. (h_new(:) > h_sat(:)))) then
        i = findloc((h_new(:) < h_res(:)-pars%h_converg) .or. (h_new(:) > h_sat(:)+pars%h_converg), .true., dim=1)
        if (i /= 0) then
            call logw("Layer moisture out of bounds after balance solution: h="// &
                     &ftop(h_new(i))//" res="//ftop(h_res(i))//" sat="//ftop(h_sat(i)), &
                     &date, cell, i, hr)
        end if
        lyr(:)%h_ = max(min(h_new(:), h_sat(:)), h_res(:))
    else
        lyr(:)%h_ = h_new(:)
    end if

    ! Sums timestep outputs into hourly outputs
    h_inf_hour           = h_inf_hour           + h_inf
    h_e_hour             = h_e_hour             + h_e
    lyr(:)%h_t_24(hr)    = lyr(:)%h_t_24(hr)    + h_t(:)
    lyr(:)%h_perc_24(hr) = lyr(:)%h_perc_24(hr) + q_out_new(:)

end subroutine iterate_profile_balance

pure subroutine build_saturated_mask(h_mean, h_sat, is_submerged, h_sat_tolerance, h_pond_mean, is_sat)
    real(rk), intent(in) :: h_mean(:), h_sat(:), h_sat_tolerance, h_pond_mean
    logical, intent(in) :: is_submerged(:)
    logical, intent(out) :: is_sat(:)

    integer :: i, b, nly, n_candidates, blk_len
    integer :: first_cand(size(h_mean)), last_cand(size(h_mean))
    logical :: in_block, use_sat_block, touches_submerged_top, touches_submerged_bot

    nly = size(h_mean)
    n_candidates = 0
    in_block = .false.
    is_sat(:) = .false.

    do i = 1, nly
        if (.not. is_submerged(i) .and. h_mean(i) >= h_sat(i) - h_sat_tolerance) then
            if (.not. in_block) then
                n_candidates = n_candidates + 1
                first_cand(n_candidates) = i
                in_block = .true.
            end if
            last_cand(n_candidates) = i
        else
            in_block = .false.
        end if
    end do

    do b = 1, n_candidates

        blk_len = last_cand(b) - first_cand(b) + 1

        touches_submerged_top = .false.
        if (first_cand(b) > 1) touches_submerged_top = is_submerged(first_cand(b)-1)

        touches_submerged_bot = .false.
        if (last_cand(b) < nly) touches_submerged_bot = is_submerged(last_cand(b)+1)

        use_sat_block = (blk_len > 1) .or. &
                        (first_cand(b) == 1 .and. h_pond_mean > 0._rk) .or. &
                        touches_submerged_top .or. &
                        touches_submerged_bot

        if (use_sat_block) then
            is_sat(first_cand(b):last_cand(b)) = .true.
        end if

    end do

end subroutine build_saturated_mask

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
