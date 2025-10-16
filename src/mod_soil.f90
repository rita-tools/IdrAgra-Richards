! Temporary modules to hold types that where originally in mod_initialization but were needed in modules that must be loaded before it.
module mod_soil
    use mod_utility, only: rk, no_value_i, splice_real, append_real, itop, itoa, no_value
    use mod_logger, only: logi, logw, loge
    use mod_databases, only: soil_db, soil_properties_database, fill_missing_n_brooks
    use mod_settings, only: pars
    implicit none
    private
    public :: soil_layer_status, soil_status, cell_information, switch_paddy_condition

type cell_information
    integer :: soil_id_normal           ! Used to look up soil_db (soil parameters are indexed accordingly)
    integer :: landuse_id               ! Used to look up crop_list, which is then used to build crop_ts%crop_id
    integer :: district_id              ! not yet implemented. todo.
    integer :: irr_method               ! 1=Surface, 2=Sprinkler, 3=Micro, 4=Flood. Used to look up irr_db
    real(rk) :: slope                   ! [m/m]
    real(rk) :: latitude                ! [?]
    real(rk) :: altitude                ! [m]
    integer :: soil_id_paddy = no_value_i
    logical :: use_paddy = .false.
    contains
    procedure, pass(cell_info) :: soil_id => cell_information_active_soil_id ! The more verbose alias helps to highlight that the function is bound to type "cell_information"
end type

type soil_layer_status
    real(rk) :: h_                        ! current water content in the layer (mm)
    real(rk) :: k_expl                    ! fraction of the layer's thickness that is explored by roots
    real(rk) :: et_frac                   ! fraction of the total ET0 for the day that should be extracted from this layer
    real(rk), dimension(24) :: h_t_24     ! transpiration out of the layer in the last 24 hours ! todo: eventually move all fluxes (h_t, h_e, h_inf, h_perc, h_capil, h_runoff) somewhere else
    real(rk), dimension(24) :: h_perc_24  ! percolation out of the layer in the last 24 hours
    real(rk), dimension(24) :: h_capil_day! layer's capillary uptake in the last 24 hours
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

! Chooses which soil id to use based on whether the cell is an active paddy or not
pure elemental function cell_information_active_soil_id(cell_info) result(active_id)
    class(cell_information), intent(in) :: cell_info
    integer :: active_id

    active_id = merge(cell_info%soil_id_paddy, cell_info%soil_id_normal,              &
                     & cell_info%use_paddy .and. cell_info%soil_id_paddy /= no_value_i)
end function cell_information_active_soil_id

subroutine switch_paddy_condition(date, cell_id, sowing_rice, harvesting_rice, cell_info, soil_stat)
    character(len=10), intent(in) :: date
    integer, intent(in) :: cell_id
    logical, intent(in) :: sowing_rice, harvesting_rice
    type(cell_information), intent(inout) :: cell_info
    type(soil_status), intent(inout) :: soil_stat

    integer :: old_id, new_id
    logical :: found

    if (sowing_rice) then
        old_id = cell_info%soil_id_normal
        cell_info%use_paddy = .true.
        if (cell_info%soil_id_paddy == no_value_i) then

            ! Tries to look for an existing soil within soil_db that is the "paddy-fied" version of the current one
            call look_for_paddy_version(cell_info%soil_id_normal, cell_info%soil_id_paddy, found)

            ! If no adeguate soil is found, creates it and appends it to soil_db
            if (.not. found) call generate_paddy_version(cell_info%soil_id_normal, cell_info%soil_id_paddy)

        end if
        call logi("Sowing rice; switching soil from id"//itop(old_id)//"to id"//itop(cell_info%soil_id_paddy), date, cell_id)
    end if

    if (harvesting_rice) then
        old_id = cell_info%soil_id_paddy
        cell_info%use_paddy = .false.
        call logi("Harvested rice; switching soil from id"//itop(old_id)//"to id"//itop(cell_info%soil_id_normal), date, cell_id)
    end if

    ! Transfers the soil status to a profile with different layers
    new_id = cell_info%soil_id()
    call transfer_soil_status(old_id, new_id, soil_stat)

end subroutine switch_paddy_condition

! Looks within soil_db for a soil that is the "paddy-fied" version of the normal_id one
subroutine look_for_paddy_version(normal_id, paddy_id, found)
    integer, intent(in) :: normal_id
    integer, intent(out) :: paddy_id
    logical, intent(out) :: found

    paddy_id = findloc(soil_db%original_id, normal_id, dim=1, back=.true.) ! back = .true. should make it faster, as paddy soils are appended at the end of soil_db

    if (paddy_id /= 0) then
        found = .true.
        call logi("Found existing paddy soil profile for soil id"//itop(normal_id)//"with id "//itoa(paddy_id)//".")
    else
        found = .false.
        paddy_id = no_value_i
    end if
end subroutine look_for_paddy_version

! Creates a new soil entry in soil_db that is the "paddy-fied" version of the normal_id one
subroutine generate_paddy_version(normal_id, paddy_id)
    integer, intent(in) :: normal_id
    integer, intent(out) :: paddy_id

    integer :: new_lyr_pos
    type(soil_properties_database) :: new_entry
    new_entry = soil_db(normal_id)
    new_entry%is_paddy = .true.
    new_entry%original_id = normal_id

    call logi("Generating paddy soil profile for soil id "//itoa(normal_id)//"...")

    call insert_soil_layer(new_entry, pars%hardpan_depth, pars%hardpan_thickness, new_lyr_pos)

    ! Modifies properties of the new layer to represent puddling
    new_entry%k_sat(new_lyr_pos) = new_entry%k_sat(new_lyr_pos) * pars%hardpan_coeff
    new_entry%n_brooks(new_lyr_pos) = no_value

    ! appends the new entry to soil_db
    soil_db = [soil_db, new_entry]
    call fill_missing_n_brooks(soil_db)
    paddy_id = size(soil_db)

    call logi("Paddy soil profile created with id "//itoa(paddy_id)//".")
end subroutine generate_paddy_version

! todo: consider deleting a layer if its thickness becomes too small (e.g. < 5 cm)
subroutine insert_soil_layer(profile, new_lyr_depth, new_lyr_thickness, new_lyr_pos)
    type(soil_properties_database), intent(inout) :: profile
    real(rk), intent(in) :: new_lyr_depth, new_lyr_thickness
    integer, intent(out) :: new_lyr_pos

    integer :: n_old, i, out_n, ins_at, donor
    real(rk) :: z_top, z_bot, z_cur_top, z_cur_bot
    real(rk) :: ovl, above, below
    real(rk) :: wsum, w_ksat, w_t_sat, w_t_fc, w_twp, w_tres, w_nbrooks

    real(rk), allocatable :: t_new(:), ksat_new(:), tsat_new(:), tfc_new(:), twp_new(:), tres_new(:), nbrooks_new(:)

    out_n = 0
    ins_at = -1
    n_old = profile%num_layers
    z_top = new_lyr_depth
    z_bot = new_lyr_depth + new_lyr_thickness

    ! Safety: clamp to profile thickness
    if (z_top < 0._rk) z_top = 0._rk

    ! First pass: build new arrays with splits and collect weighted properties for the puddled band
    allocate(t_new(0), ksat_new(0), tsat_new(0), tfc_new(0), twp_new(0), tres_new(0), nbrooks_new(0))
    wsum = 0._rk; w_ksat = 0._rk; w_t_sat = 0._rk; w_t_fc = 0._rk; w_twp = 0._rk; w_tres = 0._rk; w_nbrooks = 0._rk

    z_cur_top = 0._rk
    do i = 1, n_old
        z_cur_bot = z_cur_top + profile%thickness(i)

        ! overlap with the puddled band
        ovl = max(0._rk, min(z_cur_bot, z_bot) - max(z_cur_top, z_top))

        above = max(0._rk, min(z_top, z_cur_bot) - z_cur_top)
        below = max(0._rk, z_cur_bot - max(z_bot, z_cur_top))

        ! part ABOVE puddled band -> keep with original properties
        if (above > 0._rk) then
            call push_seg(above,                                    &
                          profile%k_sat(i), profile%t_sat(i),        &
                          profile%t_fc(i),  profile%t_wp(i),         &
                          profile%t_res(i), profile%n_brooks(i),     &
                          t_new, ksat_new, tsat_new, tfc_new,        &
                          twp_new, tres_new, nbrooks_new, out_n)
            if (ins_at < 0 .and. z_cur_top + above >= z_top) ins_at = out_n + 1
        end if

        ! middle (overlap) contributes to new layer weighted properties, not added now
        if (ovl > 0._rk) then
            wsum      = wsum      + ovl
            w_ksat    = w_ksat    + ovl * profile%k_sat(i)
            w_t_sat    = w_t_sat    + ovl * profile%t_sat(i)
            w_t_fc     = w_t_fc     + ovl * profile%t_fc(i)
            w_twp     = w_twp     + ovl * profile%t_wp(i)
            w_tres    = w_tres    + ovl * profile%t_res(i)
            w_nbrooks = w_nbrooks + ovl * profile%n_brooks(i)
        end if

        ! part BELOW puddled band -> keep with original properties
        if (below > 0._rk) then
            call push_seg(below,                                    &
                          profile%k_sat(i), profile%t_sat(i),        &
                          profile%t_fc(i),  profile%t_wp(i),         &
                          profile%t_res(i), profile%n_brooks(i),     &
                          t_new, ksat_new, tsat_new, tfc_new,        &
                          twp_new, tres_new, nbrooks_new, out_n)
            if (ins_at < 0 .and. z_cur_bot - below >= z_top) ins_at = out_n + 1
        end if

        z_cur_top = z_cur_bot
    end do

    if (ins_at < 0) ins_at = out_n + 1 ! if band is after the last split

    ! Derive weighted properties for the puddled layer; if wsum==0 (hole), borrow nearest layer props
    if (wsum <= 0._rk) then
        ! Find donor properties (nearest layer around z_top)
        donor = nearest_layer_at(profile, z_top)
        w_ksat    = profile%k_sat(donor)
        w_t_sat    = profile%t_sat(donor)
        w_t_fc     = profile%t_fc(donor)
        w_twp     = profile%t_wp(donor)
        w_tres    = profile%t_res(donor)
        w_nbrooks = profile%n_brooks(donor)
    else
        w_ksat    = w_ksat    / wsum
        w_t_sat   = w_t_sat   / wsum
        w_t_fc    = w_t_fc    / wsum
        w_twp     = w_twp     / wsum
        w_tres    = w_tres    / wsum
        w_nbrooks = w_nbrooks / wsum
    end if

    ! Insert the new puddled layer at position ins_at
    call insert_at(ins_at, new_lyr_thickness, w_ksat, w_t_sat, w_t_fc, w_twp, w_tres, w_nbrooks, &
                   t_new, ksat_new, tsat_new, tfc_new, twp_new, tres_new, nbrooks_new, out_n)

    ! Commit back to profile
    call move_alloc(t_new,      profile%thickness)
    call move_alloc(ksat_new,   profile%k_sat)
    call move_alloc(tsat_new,   profile%t_sat)
    call move_alloc(tfc_new,    profile%t_fc)
    call move_alloc(twp_new,    profile%t_wp)
    call move_alloc(tres_new,   profile%t_res)
    call move_alloc(nbrooks_new,profile%n_brooks)
    profile%num_layers = out_n

    new_lyr_pos = ins_at
end subroutine insert_soil_layer

subroutine push_seg(thk, ksat, tsat, tfc, twp, tres, nbrooks, tA, kA, tsA, tfA, twA, trA, nA, out_n)
    real(rk), intent(in) :: thk, ksat, tsat, tfc, twp, tres, nbrooks
    real(rk), allocatable, intent(inout) :: tA(:), kA(:), tsA(:), tfA(:), twA(:), trA(:), nA(:)
    integer, intent(inout) :: out_n

    call append_real(tA, thk); call append_real(kA, ksat); call append_real(tsA, tsat)
    call append_real(tfA, tfc); call append_real(twA, twp); call append_real(trA, tres); call append_real(nA, nbrooks)
    out_n = out_n + 1
end subroutine

subroutine insert_at(pos, thk, ksat, tsat, tfc, twp, tres, nbrooks, tA, kA, tsA, tfA, twA, trA, nA, out_n)
    integer, intent(in) :: pos
    real(rk), intent(in) :: thk, ksat, tsat, tfc, twp, tres, nbrooks
    real(rk), allocatable, intent(inout) :: tA(:), kA(:), tsA(:), tfA(:), twA(:), trA(:), nA(:)
    integer, intent(inout) :: out_n

    call splice_real(tA, pos, thk)
    call splice_real(kA, pos, ksat)
    call splice_real(tsA, pos, tsat)
    call splice_real(tfA, pos, tfc)
    call splice_real(twA, pos, twp)
    call splice_real(trA, pos, tres)
    call splice_real(nA, pos, nbrooks)
    out_n = out_n + 1
end subroutine

integer function nearest_layer_at(p, z) result(idx)
    type(soil_properties_database), intent(in) :: p
    real(rk), intent(in) :: z
    real(rk) :: cum
    integer :: i
    cum = 0._rk
    do i=1,p%num_layers
        if (z <= cum + p%thickness(i)) then
            idx = i
            return
        end if
        cum = cum + p%thickness(i)
    end do
    idx = p%num_layers
end function

subroutine transfer_soil_status(old_id, new_id, soil_stat)
    integer, intent(in) :: old_id, new_id
    type(soil_status), intent(inout) :: soil_stat

    integer :: i, j, n_old, n_new
    real(rk), allocatable :: th_old(:), th_new(:)
    real(rk), allocatable :: theta_old(:)
    real(rk), allocatable :: W(:,:)  ! overlap thickness mm (old x new)
    type(soil_status) :: snew
    real(rk) :: sum_et, hj, kexp_j, et_j, tot

    ! Geometry
    n_old = soil_db(old_id)%num_layers
    n_new = soil_db(new_id)%num_layers
    th_old = soil_db(old_id)%thickness
    th_new = soil_db(new_id)%thickness

    ! Guard: make sure old state matches old geometry
    if (.not. allocated(soil_stat%lyr) .or. size(soil_stat%lyr) /= n_old) then
        ! If mismatch, initialize a neutral old state with theta = t_fc as a fallback
        allocate(soil_stat%lyr(n_old))
        do i=1,n_old
            soil_stat%lyr(i)%h_      = soil_db(old_id)%t_fc(i) * th_old(i)
            soil_stat%lyr(i)%k_expl  = 1._rk
            soil_stat%lyr(i)%et_frac = 0._rk
            soil_stat%lyr(i)%h_t_24  = 0._rk
            soil_stat%lyr(i)%h_perc_24 = 0._rk
            soil_stat%lyr(i)%h_capil_day = 0._rk
        end do
    end if

    ! Build overlap matrix W(i,j)
    allocate(W(n_old, n_new))
    call compute_overlap_matrix(th_old, th_new, W)

    ! Old thetas
    allocate(theta_old(n_old))
    do i=1,n_old
        theta_old(i) = merge(soil_stat%lyr(i)%h_ / max(th_old(i), 1.0e-9_rk), 0._rk, th_old(i) > 0._rk)
    end do

    ! Allocate new status and fill
    snew = soil_stat              ! copy scalars (ponding etc.)
    if (allocated(snew%lyr)) deallocate(snew%lyr)
    allocate(snew%lyr(n_new))

    ! h_ (mm), k_expl, et_frac
    do j = 1, n_new
        hj = 0._rk; kexp_j = 0._rk; et_j = 0._rk
        do i = 1, n_old
            if (W(i,j) > 0._rk) then
                hj     = hj + theta_old(i) * W(i,j)
                kexp_j = kexp_j + soil_stat%lyr(i)%k_expl  * W(i,j)
                ! spread et_frac by thickness share of the old layer
                et_j   = et_j + soil_stat%lyr(i)%et_frac * (W(i,j) / max(th_old(i), 1.0e-9_rk))
            end if
        end do
        snew%lyr(j)%h_      = hj
        snew%lyr(j)%k_expl  = merge(kexp_j / th_new(j), 0._rk, th_new(j) > 0._rk)
        snew%lyr(j)%et_frac = et_j
        snew%lyr(j)%h_t_24      = 0._rk     ! reset flux histories after topology change
        snew%lyr(j)%h_perc_24   = 0._rk
        snew%lyr(j)%h_capil_day = 0._rk
    end do

    ! Renormalizes et_frac to sum to 1 if nonzero
    sum_et = 0._rk
    do j=1,n_new
        sum_et = sum_et + snew%lyr(j)%et_frac
    end do
    if (sum_et > 0._rk) then
        do j=1,n_new
            snew%lyr(j)%et_frac = snew%lyr(j)%et_frac / sum_et
        end do
    else
        ! default: weight by thickness
        tot = 0._rk
        do j=1,n_new; tot = tot + th_new(j); end do
        if (tot > 0._rk) then
            do j=1,n_new
                snew%lyr(j)%et_frac = th_new(j) / tot
            end do
        else
            do j=1,n_new
                snew%lyr(j)%et_frac = 0._rk
            end do
        end if
    end if

    ! Updates t_average (theta weighted by et_frac)
    snew%t_average = 0._rk
    do j=1,n_new
        snew%t_average = snew%t_average + (snew%lyr(j)%h_ / max(th_new(j), 1.0e-9_rk)) * snew%lyr(j)%et_frac
    end do

    ! Commit
    call move_alloc(snew%lyr, soil_stat%lyr)
    soil_stat%h_pond  = snew%h_pond
    soil_stat%fw      = snew%fw
    soil_stat%fe      = snew%fe
    soil_stat%t_average = snew%t_average
    soil_stat%h_e_24  = snew%h_e_24
    soil_stat%h_inf_24= snew%h_inf_24
    soil_stat%h_runoff= snew%h_runoff
end subroutine transfer_soil_status

subroutine compute_overlap_matrix(thA, thB, W)
    real(rk), intent(in)  :: thA(:), thB(:)
    real(rk), intent(out) :: W(:,:)
    integer :: ia, ib, na, nb
    real(rk) :: a_top, a_bot, b_top, b_bot, ovl
    na = size(thA); nb = size(thB)
    W = 0._rk
    a_top = 0._rk
    do ia=1,na
        a_bot = a_top + thA(ia)
        b_top = 0._rk
        do ib=1,nb
            b_bot = b_top + thB(ib)
            ovl = max(0._rk, min(a_bot, b_bot) - max(a_top, b_top))
            if (ovl > 0._rk) W(ia,ib) = ovl
            b_top = b_bot
        end do
        a_top = a_bot
    end do
end subroutine

end module mod_soil