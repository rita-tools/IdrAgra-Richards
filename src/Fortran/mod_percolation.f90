module mod_percolation
use mod_settings, only: pars
use mod_databases, only: soil_db, liu_capillary_params, van_genuchten_params
use mod_utility, only: rk, ftop, itop, no_value, positive
use mod_logger, only: logi, logw, loge
use mod_soil, only: soil_layer_status, lyr_depth_mm
implicit none
private
public :: percolate, capillary_rise, distribute_cap_rise, cap_percolation_fluxes, build_percolation_fluxes

contains

! Brooks & Corey, 1966 - Properties of porous media affecting fluid flow
subroutine percolate(h_lyr, id, ly, wtable_z, h_perc)
    real(rk), intent(in) :: h_lyr, wtable_z
    integer, intent(in) :: id, ly
    real(rk), intent(out) :: h_perc

    real(rk) :: t_lyr, thickness, t_sat, t_res, k_sat, n_brooks

    thickness = soil_db(id)%thickness(ly)
    t_sat = soil_db(id)%t_sat(ly)
    t_res = soil_db(id)%t_res(ly)
    k_sat = soil_db(id)%k_sat(ly)
    n_brooks = soil_db(id)%vg(ly)%n

    t_lyr = h_lyr / thickness

    ! At residual humidity, there is no percolation
    if (t_lyr <= t_res) then
        h_perc = 0.0
        return

    ! At saturation, percolation equals k_sat*
    ! (*or: depends on darcy's law, if the layer was already saturated at the beginning of the hour)
    else if (t_lyr >= t_sat) then
        h_perc = k_sat

    ! At intermediate moisture, the h_perc = k, where k is a function of k_sat and soil water content
    else
        h_perc = k_sat * ((t_lyr - t_res) / (t_sat - t_res))**n_brooks ! Note that using all h_ instead of all t_ would be mathematically equivalent

    end if

    ! a non-saturated layer partially covered by the water table can be thought of as 2 sublayers, with the bottom one being entirely under the water table;
    ! if we applied darcy's law to that sublayer we would get z_top=p_bot --> q=0 --> no percolation
    if (wtable_z*1000._rk <= lyr_depth_mm(id, ly, "bottom")) h_perc = 0._rk

end subroutine percolate

subroutine build_percolation_fluxes(s_id, h_mean, h_sat, thickness, k_sat, z_eff, mm_to_face, &
                                  & is_submerged, z_wt, h_pond_mean, h_perc)

    integer, intent(in) :: s_id
    real(rk), intent(in) :: z_wt, h_pond_mean
    real(rk), intent(in) :: h_mean(:), h_sat(:), thickness(:), k_sat(:), z_eff(:), mm_to_face(:)
    logical, intent(in) :: is_submerged(:)
    real(rk), intent(out) :: h_perc(:)

    integer :: i, nly, n_blocks
    integer :: first_blk(size(h_mean)), last_blk(size(h_mean))
    logical :: is_sat(size(h_mean))
    real(rk) :: delta_z, delta_head, k_face, eff_sat
    real(rk) ::head(size(h_mean)), k_act(size(h_mean)), eff_sat_arr(size(h_mean))

    nly = size(h_mean)
    h_perc(:) = 0._rk
    eff_sat_arr(:) = 0._rk

    call find_saturated_blocks(h_mean, h_sat, is_submerged, pars%h_sat_tol, h_pond_mean, &
                             & first_blk, last_blk, n_blocks, is_sat)

    do i = 1, nly

        ! Special cases
        if (is_sat(i)) cycle
        if (is_submerged(i)) then
            k_act(i) = k_sat(i)
            eff_sat_arr(i) = 1._rk
            head(i) = z_eff(i)
            cycle
        end if

        ! Effective saturation
        eff_sat = (h_mean(i)/thickness(i) - soil_db(s_id)%t_res(i)) / &
                  (soil_db(s_id)%t_sat(i) - soil_db(s_id)%t_res(i))
        eff_sat_arr(i) = eff_sat

        ! Unsaturated hydraulic conductivity (mm/hr)
        k_act(i) = k_sat(i) * eff_sat**(3._rk + 2._rk/soil_db(s_id)%lambda(i))

        ! Total hydraulic head (unsaturated layers)
        head(i) = get_unsat_hydraulic_head(eff_sat, z_eff(i), soil_db(s_id)%vg(i))
        if (i == 1 .and. h_pond_mean > 0._rk) head(i) = head(i) + h_pond_mean

    end do

    ! Total hydraulic head (saturated layers)
    do i = 1, n_blocks
        call solve_saturated_block(first_blk(i), last_blk(i), nly, head(:), k_act(:), eff_sat_arr(:), &
                                 & k_sat(:), z_eff(:), mm_to_face(:), is_submerged(:), z_wt, h_pond_mean)
    end do

    do i = 1, nly-1

        if (is_submerged(i+1)) then
            ! Applies darcy's law between layer i's midpoint and the water table
            h_perc(i) = k_act(i) * (head(i) - z_wt) / mm_to_face(i)

            ! We set deeper layers fluxes equal to this boundary flux
            ! Note: this is not to be intended as a true representation of groundwater flow; rather, it's a simple way to:
            !   1. keep submerged layers saturated using the same balance equation (assuming no et or cap rise)
            !   2. allow groundwater recharge to always be equal to the amount of water percolating out of the last layer
            h_perc(i+1:nly) = h_perc(i)
            exit
        end if

        ! Darcy flux rate (mm/hr) between the midpoints of layer i and i+1
        delta_z = mm_to_face(i) + mm_to_face(i+1)
        delta_head = head(i) - head(i+1)
        k_face = delta_z / (mm_to_face(i)/k_act(i) + mm_to_face(i+1)/k_act(i+1))
        h_perc(i) = k_face * delta_head / delta_z

    end do

    ! Last layer: free-drainage rate unless submerged bookkeeping applies
    h_perc(nly) = merge(h_perc(nly-1), k_act(nly), is_submerged(nly))

end subroutine build_percolation_fluxes

pure subroutine find_saturated_blocks(h_mean, h_sat, is_submerged, h_sat_tolerance, h_pond_mean, &
                                    & first_blk, last_blk, n_blocks, is_sat)
    real(rk), intent(in) :: h_mean(:), h_sat(:), h_sat_tolerance, h_pond_mean
    logical, intent(in) :: is_submerged(:)
    integer, intent(out) :: first_blk(:), last_blk(:), n_blocks
    logical, intent(out) :: is_sat(:)

    integer :: i, b, nly, n_candidates, blk_len
    integer :: first_cand(size(h_mean)), last_cand(size(h_mean))
    logical :: in_block, use_sat_block, touches_submerged_top, touches_submerged_bot

    nly = size(h_mean)
    n_candidates = 0
    in_block = .false.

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

    n_blocks = 0
    is_sat(:) = .false.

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
            n_blocks = n_blocks + 1
            first_blk(n_blocks) = first_cand(b)
            last_blk(n_blocks) = last_cand(b)
            is_sat(first_blk(n_blocks):last_blk(n_blocks)) = .true.
        end if

    end do

end subroutine find_saturated_blocks

pure subroutine solve_saturated_block(first_sat, last_sat, nly,                &
                                    & head, k_act, eff_sat,             &
                                    & k_sat, z_eff, mm_to_face,                &
                                    & is_submerged, z_wt, h_pond_mean)

    integer, intent(in) :: first_sat, last_sat, nly
    real(rk), intent(inout) :: head(:), k_act(:), eff_sat(:)
    real(rk), intent(in) :: k_sat(:), z_eff(:), mm_to_face(:), z_wt, h_pond_mean
    logical, intent(in) :: is_submerged(:)

    integer :: j
    real(rk) :: q_sat, r_top, r_bot, r_int, head_top, head_bot, z_bot_face

    ! --- top boundary ---
    if (first_sat > 1) then
        head_top = head(first_sat-1)
        r_top = mm_to_face(first_sat-1) / positive(k_act(first_sat-1)) + &
                mm_to_face(first_sat  ) / positive(k_sat(first_sat))
    else
        ! surface head = pond depth (0 if no pond)
        head_top = h_pond_mean
        r_top = mm_to_face(1) / positive(k_sat(1))
    end if

    ! --- internal saturated resistances ---
    r_int = 0._rk
    do j = first_sat, last_sat-1
        r_int = r_int + mm_to_face(j  ) / positive(k_sat(j  )) + &
                        mm_to_face(j+1) / positive(k_sat(j+1))
    end do

    ! --- bottom boundary + flux ---
    if (last_sat < nly) then

        if (is_submerged(last_sat+1)) then
            ! WT boundary
            head_bot = z_wt
            r_bot = mm_to_face(last_sat) / positive(k_sat(last_sat))
            q_sat = max(0._rk, (head_top - head_bot) / positive(r_top + r_int + r_bot))
        else
            ! lower unsaturated neighbour
            head_bot = head(last_sat+1)
            r_bot = mm_to_face(last_sat  ) / positive(k_sat(last_sat  )) + &
                    mm_to_face(last_sat+1) / positive(k_act(last_sat+1))
            q_sat = max(0._rk, (head_top - head_bot) / positive(r_top + r_int + r_bot))
        end if

        ! reconstruct heads downward from the top boundary
        head(first_sat) = head_top - q_sat * r_top

        do j = first_sat+1, last_sat
            head(j) = head(j-1) - q_sat * ( mm_to_face(j-1) / positive(k_sat(j-1)) + &
                                            mm_to_face(j  ) / positive(k_sat(j  )) )
        end do

    else
        ! block reaches profile bottom: free drainage
        q_sat = k_sat(nly)

        z_bot_face = z_eff(nly) - mm_to_face(nly)
        head(nly) = z_bot_face + q_sat * mm_to_face(nly) / positive(k_sat(nly))

        do j = nly-1, first_sat, -1
            head(j) = head(j+1) + q_sat * ( mm_to_face(j  ) / positive(k_sat(j  )) + &
                                            mm_to_face(j+1) / positive(k_sat(j+1)) )
        end do
    end if

    eff_sat(first_sat:last_sat) = 1._rk
    k_act(first_sat:last_sat) = k_sat(first_sat:last_sat)

end subroutine solve_saturated_block

function get_unsat_hydraulic_head(eff_sat, z_eff, vg) result(hydr_head)
    real(rk), intent(in) :: eff_sat, z_eff
    type(van_genuchten_params), intent(in) :: vg
    real(rk) :: hydr_head, psi_mm

    ! Pressure head: 0 for saturation, negative for unsaturated conditions.
    psi_mm = ((eff_sat**(-1._rk/vg%m) - 1._rk)**(1._rk/vg%n)) / vg%a

    ! Hydraulic head
    hydr_head = -psi_mm + z_eff
end function get_unsat_hydraulic_head

subroutine cap_percolation_fluxes(q_out, h_mean, h_res, h_sat, h0, h_t, h_capil)
    real(rk), intent(inout) :: q_out(:)
    real(rk), intent(in) :: h_mean(:), h_res(:), h_sat(:), h0(:), h_t(:), h_capil(:)

    integer :: i, nly
    real(rk) :: in_cap

    nly = size(q_out)

    ! downward-only + donor availability
    do i = 1, nly
        q_out(i) = max(0._rk, q_out(i))
        q_out(i) = min(q_out(i), max(0._rk, h_mean(i) - h_res(i)))
    end do

    ! receiver / inflow cap
    do i = nly, 2, -1
        in_cap = h_sat(i) - h0(i) + q_out(i) + h_t(i) - h_capil(i)
        q_out(i-1) = min(q_out(i-1), max(0._rk, in_cap))
    end do

end subroutine cap_percolation_fluxes

! Capillary rise model reference:
!   Liu, Pereira, Fernando, 2006
!   Fluxes through the bottom boundary of the root zone in silty soils: Parametric approaches to estimate groundwater contribution and percolation
!   Agricultural water management 84(2006):27-40
! todo: for bare soil, use 1m and consider evaporation only (also in place of transpiration eq 7)
function capillary_rise(root_z, wtable_z, h_et0, h_t_pot, lyr, liu, cell, s_id, date, hr) result(h_cap_rise)
    real(rk), intent(in) :: root_z, wtable_z ! root and water table depths from soil surface (positive, m)
    real(rk), intent(in) :: h_et0, h_t_pot ! ET0 and potential transpiration (mm/hour)
    integer, intent(in) :: cell, s_id, hr
    character(len=10), intent(in) :: date
    type(liu_capillary_params), intent(in) :: liu ! a3-4 and b1-4 parameters from Liu's paper
    type(soil_layer_status), intent(in) :: lyr(:)
    real(rk) :: h_cap_rise, h_cap_pot
    real(rk) :: delta_z, d_z_shift, d_z_crit
    real(rk) :: w_fc_root, w_wp_root, a2, w_crit, w_steady, w_root ! water storage variables (mm)

    delta_z = wtable_z - root_z
    if (delta_z < 0) then
        call logw("water table seems to be above the root zone depth. This is incompatible with the capillary rise model. "//&
                 &" ensure that the root can't extend into the acquifer.", date, cell, hour=hr)
        h_cap_rise = 0._rk
        return
    end if

    ! Distance between water table and root, + 1 m shift
    d_z_shift = delta_z + 1._rk ! Shift for consistency with Liu et al., in which root length is fixed at 1 m and groundwater depth is relative to the surface.
                                ! Here, we allow variable root depths and consider groundwater depth relative to root depth
                                ! (but offset by 1, so that when root_z = 1 m the equations become equivalent to Liu et al., because then dz_shift = wtable_z = Dw [in the paper]).

    ! Calculates the a1 and a2 parameters
    w_fc_root = sum(lyr(:)%k_expl * soil_db(s_id)%t_fc(:) * soil_db(s_id)%thickness(:)) ! a1
    w_wp_root = sum(lyr(:)%k_expl * soil_db(s_id)%t_wp(:) * soil_db(s_id)%thickness(:))
    a2 = 1.1_rk * (w_fc_root + w_wp_root) / 2._rk

    ! Liu et al. Eq. 4
    ! Critical water storage: water storage below which upward fluxes initiate.
    ! In reality, this also depends on ET demand, but it's only noticeable when d_z_shift is high -
    ! - and in that case, the upward fluxes are very small anyway.
    w_crit = w_fc_root * d_z_shift**liu%b1

    ! Liu et al. Eq. 5
    w_steady = a2 * d_z_shift**liu%b2

    ! Liu et al. Eq. 6 ! The v2 equation here had + (-1 + root_z) on the right-hand side. This version is more consistent with Liu.
    ! Distance between water table and root zone below which capillary rise can fully meet ET demand (h_cap_pot = h_et_pot)
    if (h_et0 <= 4._rk / 24._rk) then
        d_z_crit = liu%a3 * h_et0 * 24._rk + liu%b3
    else
        d_z_crit = liu%a3 * 4._rk + liu%b3
    end if

    ! Liu et al. Eq. 7
    ! Maximum capillary rise, depends on water table depth but is limited by transpiration demand
    if (d_z_shift <= d_z_crit) then ! Note: This might look like we are comparing a shifted depth with a non-shifted depth. But the key here is that the left term was shifted to make sure it's consistent with Liu's formulation, and the right term was obtained as a function of ET only - so it's necessarily consistent as well.
        h_cap_pot = h_t_pot
    else
        h_cap_pot = min(liu%a4 * d_z_shift**liu%b4 / 24._rk, h_t_pot)
    end if

    ! Liu et al. Eq. 9
    w_root = sum(lyr(:)%k_expl * lyr(:)%h_)

    if (w_root >= w_crit) then
        h_cap_rise = 0._rk ! soil too wet to trigger rise
    else if (w_root > w_steady) then
        h_cap_rise = h_cap_pot * (w_crit - w_root) / max(1.0e-9_rk, w_crit - w_steady)
    else
        h_cap_rise = h_cap_pot ! soil very dry, pulls a lot from groundwater
    end if

end function capillary_rise

! Distributes h_cap_rise into the rootzone layers
subroutine distribute_cap_rise(h_cap_rise, root_z, s_id, hr, lyr)
    real(rk), intent(in) :: h_cap_rise, root_z
    integer, intent(in) :: s_id, hr
    type(soil_layer_status), intent(inout) :: lyr(:)

    integer :: bottom_lyr, i
    real(rk) :: h_sat, h_lyr, h_free, h_remaining, tot_depth

    lyr(:)%h_capil_24(hr) = 0._rk
    if (h_cap_rise <= 0) return

    tot_depth = 0._rk
    h_remaining = h_cap_rise

    do i = 1, size(lyr)
        tot_depth = tot_depth + soil_db(s_id)%thickness(i)
        if (root_z*1000._rk <= tot_depth) then
            bottom_lyr = max(i - 1, 1)
            exit
        end if
    end do

    ! Temporarily fills the bottom layer up to saturation, then redistributes the excess to upper layers
    ! Todo: consider implementing a distribution equation based on thickness and depth of each layer
    do i = bottom_lyr, 1, -1 ! goes from bottom layer to layer 1 going backwards (-1)
        h_sat = soil_db(s_id)%t_sat(i) * soil_db(s_id)%thickness(i)
        h_lyr = lyr(i)%h_
        h_free = h_sat - h_lyr
        if (h_remaining <= h_free) then
            lyr(i)%h_capil_24(hr) = h_remaining
            exit
        else
            lyr(i)%h_capil_24(hr) = h_sat - h_lyr
            h_remaining = h_remaining - lyr(i)%h_capil_24(hr)
            if (i == 1) call logw("A cell with soil id"//itop(s_id)//"couldn't accept"//ftop(h_remaining)//"mm of capillary "// &
                                & "rise due to reaching full saturation", hour=hr)
        end if
    end do

    call ensure_fringe_wetting (s_id, bottom_lyr, hr, lyr(:))
end subroutine distribute_cap_rise

! Gives extra water to layers below the rootzone if they are drier than the rootzone's bottom layer
! Todo: consider implemnting a distribution which follows a curve bringing layers closer to the water table closer to saturation
subroutine ensure_fringe_wetting(s_id, bottom, hr, lyr)
    integer, intent(in) :: s_id, bottom, hr
    type(soil_layer_status), intent(inout) :: lyr(:)
    real(rk) :: t_target, t_lyr, h_capil_target
    integer :: i

    t_target = (lyr(bottom)%h_ + lyr(bottom)%h_capil_24(hr)) / soil_db(s_id)%thickness(bottom)

    do i = bottom + 1, size(lyr)
        t_lyr = lyr(i)%h_ / soil_db(s_id)%thickness(i)
        if (t_lyr >= t_target) cycle
        h_capil_target = (t_target - t_lyr) * soil_db(s_id)%thickness(i) ! Tries to reach the same theta as the rootzone's bottom layer...
        lyr(i)%h_capil_24(hr) = min(h_capil_target, (soil_db(s_id)%t_sat(i) - t_lyr) * soil_db(s_id)%thickness(i)) ! But is capped by saturation
    end do
end subroutine ensure_fringe_wetting

! OLD FUNCTION from IdrAgra v2, reported for reference
function cap_rise(sr, depth_under_rz, theta_act, theta_fc, theta_wp, &
                 & transp_pot, eva_pot, a3, a4, b1, b2, b3, b4)

    real(rk),intent(in)::sr                 ! root zone depth (Sr) [m]
    real(rk),intent(in)::depth_under_rz      ! water table under root zone depth [m]
    !
    ! Theta values in this function are dimensionless
    real(rk),intent(in)::theta_act           ! actual water content [-]
    real(rk),intent(in)::theta_fc            ! water content at field capacity [-]
    real(rk),intent(in)::theta_wp            ! water content at wilting point [-]
    !
    real(rk),intent(in)::transp_pot          ! potential transpiration [mm/h]
    real(rk),intent(in)::eva_pot            ! potential evaporation [mm/h]
    !
    real(rk),intent(in)::a3                 ! a3 value (Tables 5 & 7) [-]
    real(rk),intent(in)::a4                 ! a4 value (Tables 5 & 7) [-]
    real(rk),intent(in)::b1                 ! b1 value (Tables 5 & 7) [-]
    real(rk),intent(in)::b2                 ! b2 value (Tables 5 & 7) [-]
    real(rk),intent(in)::b3                 ! b3 value (Tables 5 & 7) [-]
    real(rk),intent(in)::b4                 ! b4 value (Tables 5 & 7) [-]
    !
    real(rk)::cap_rise                      ! capillary rise (output) [mm/h]
    !
    real(rk)::theta_wc                       ! critical soil water storage [-]
    real(rk)::theta_ss                       ! steady soil water storage [-]
    !
    real(rk)::dwc                           ! critical groundwater depth [m]
    real(rk)::h_cap_pot                     ! potential capillary flux [mm/h]

    ! Soil water storage
    theta_wc = theta_fc*(1.+depth_under_rz)**b1                         ! Eq. 4
    theta_ss = 1.1*(theta_fc+theta_wp)/2. * (1+depth_under_rz)**b2      ! Eq. 5

    ! Critical groundwater depth (Eq. 6)
    if(transp_pot+eva_pot<=4./24.)then                               ! (if ET <= 4 mm d-1)
        dwc = a3*(transp_pot+eva_pot)*24.+b3+(-1.+sr) !EAC: adjust dwc if sr < 1
    else
        dwc =(a3*4.+b3) +(-1.+sr) ! EAC: in original paper is 1.4 but it is a general form
    end if

    ! Potential capillary flux (Eq. 7)
    h_cap_pot = (a4*(1+depth_under_rz)**b4)/24.
    h_cap_pot = min(transp_pot, h_cap_pot) ! TODO: check
    ! if(1+depth_under_rz <= dwc)  gmax = max(transp_pot,gmax)
    if (1 + depth_under_rz <= dwc)  h_cap_pot = transp_pot

    cap_rise = h_cap_pot

    ! Capillary rise (Eq. 9)
    if(theta_act < theta_ss)then
        cap_rise = h_cap_pot
    else if(theta_act < theta_wc) then
        cap_rise = h_cap_pot*(theta_wc-theta_act)/(theta_wc-theta_ss)
    else
        cap_rise = 0.
    end if
end function cap_rise

end module mod_percolation