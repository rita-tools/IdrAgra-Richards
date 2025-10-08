module mod_crop
use mod_databases, only: land_db, crop_db
use mod_utility, only: rk, pi, no_value, pause_and_stop, itop, no_value_i, ftop, ftoa
use mod_logger, only: loge, logi, logw
use mod_spacetime, only: get_daylight_hrs, is_leap, update_doy
use mod_decision_tables, only: consult_decision_table
use mod_settings, only: opts, pars, arg
use mod_stray_types, only: cell_information
implicit none
private
public :: update_crop_status, initialize_crop_ts, crop_time_series, set_starting_crops

type crop_time_series ! (day of simulation, cell)
    logical, allocatable :: is_growing (:,:) ! whether a crop is currently growing in the cell
    integer, allocatable :: id (:,:)
    real(rk), allocatable :: gdd (:,:)       ! accumulated growing degree days
    real(rk), allocatable :: root_z (:,:)
    real(rk), allocatable :: kc_b (:,:)
    real(rk), allocatable :: lai (:,:)
    real(rk), allocatable :: height (:,:)
    real(rk), allocatable :: cn_pheno (:,:)
    real(rk), allocatable :: vern_days (:,:) ! accumulated vernalization days
end type

contains

subroutine initialize_crop_ts(c_ts)
    type(crop_time_series), intent(out) :: c_ts

    allocate(c_ts%is_growing(0:opts%sim_length, opts%tot_cells))
    allocate(c_ts%id        (0:opts%sim_length, opts%tot_cells))
    allocate(c_ts%gdd       (0:opts%sim_length, opts%tot_cells))
    allocate(c_ts%root_z    (0:opts%sim_length, opts%tot_cells))
    allocate(c_ts%kc_b       (0:opts%sim_length, opts%tot_cells))
    allocate(c_ts%lai       (0:opts%sim_length, opts%tot_cells))
    allocate(c_ts%height    (0:opts%sim_length, opts%tot_cells))
    allocate(c_ts%cn_pheno  (0:opts%sim_length, opts%tot_cells))
    allocate(c_ts%vern_days (0:opts%sim_length, opts%tot_cells))

    ! Initializes the time series for the entire simulation, for each cell, as baresoil condition (will be overwritten day-by-day after sowing)
    call set_baresoil(c_ts)
end subroutine initialize_crop_ts

subroutine set_baresoil(c_ts, day, cell)
    type(crop_time_series), intent(inout) :: c_ts
    integer, intent(in), optional :: day, cell

    ! Sets the entire array if cell and day are unspecified
    if (.not. present(cell) .and. .not. present(day)) then
        c_ts%is_growing = .false.
        c_ts%id = 0
        c_ts%gdd = 0
        c_ts%root_z = 0
        c_ts%kc_b = 0
        c_ts%lai = 0
        c_ts%height = 0
        c_ts%cn_pheno = 0
        c_ts%vern_days = 0
        return
    end if

    ! Modifies only this day for this cell, if optional arguments are present
    c_ts%is_growing(day, cell) = .false.
    c_ts%id(day, cell) = 0
    c_ts%gdd(day, cell) = 0
    c_ts%root_z(day, cell) = 0
    c_ts%kc_b(day, cell) = 0
    c_ts%lai(day, cell) = 0
    c_ts%height(day, cell) = 0
    c_ts%cn_pheno(day, cell) = 0
    c_ts%vern_days(day, cell) = 0
end subroutine set_baresoil

! sets the starting condition for crops in all cells by simulating crop growth for a year before simulation start
! This subroutine behaves like update_crop_status, but:
!   1) doesn't consult decision tables and
!   2) only fills c_ts on the last day (c_ts%...(0,:))
subroutine set_starting_crops(cell_i, temp_max, temp_min, c_ts)
    type(cell_information), intent(in) :: cell_i(:)
    real(rk), intent(in) :: temp_max(:,:), temp_min(:,:)
    type(crop_time_series), intent(inout) :: c_ts

    real(rk) :: gdd, vern_days
    integer :: last_day, c, s_id, l_id, next_c_id, c_id, day, doy, year
    logical :: is_growing

    print *, ''
    call logi("Setting initial crop condition...")

    if (opts%sim_length < 365) then
        call loge("simulation length can't be less than 365 days, due to needing a full year &
                  &of weather data in order to set a reasonable starting condition for crops.")
        call pause_and_stop
    end if
    last_day = merge(366, 365, is_leap(opts%start_date%year))

    do c = 1, opts%tot_cells
        l_id = cell_i(c)%landuse_id
        if (size(land_db(l_id)%crop_ids) == 0) cycle ! no crops need to be sown --> starting condition is necessarily baresoil (default)

        s_id = cell_i(c)%soil_id
        doy = opts%start_date%doy
        year = opts%start_date%year
        is_growing = .false.
        c_id = 0

        do day = 1, last_day

            if (.not. is_growing) then
                call find_next_crop_id(l_id, doy, next_c_id)

                ! Sows if the day is within the sowing window of the next crop
                if (doy >= crop_db(next_c_id)%sow_date_min .and.                              &
                   & doy <= crop_db(next_c_id)%sow_date_min + crop_db(next_c_id)%sow_delay_max) then
                    is_growing = .true.
                    gdd = 0
                    vern_days = 0
                    c_id = next_c_id
                end if

            else
                call update_gdd(c_id, temp_max(day,c), temp_min(day,c), doy, cell_i(c)%latitude, vern_days, gdd)

                ! Harvests if doy reaches harv_date_max or if gdd reaches the max for the crop
                if (doy == crop_db(c_id)%harv_date_max .or. gdd == maxval(crop_db(c_id)%gdd_prog(:))) then
                    is_growing = .false.
                    gdd = 0
                    vern_days = 0
                    c_id = 0
                end if

            end if

            if (day == last_day .and. c_id /= 0) then
                c_ts%is_growing(0,c) = is_growing
                c_ts%id(0,c) = c_id
                c_ts%gdd(0,c) = gdd
                c_ts%vern_days(0,c) = vern_days
                call get_crop_growth_using_gdd(gdd, c_id, c_ts%lai(0,c), c_ts%kc_b(0,c), c_ts%height(0,c), &
                                              & c_ts%root_z(0,c), c_ts%cn_pheno(0,c)                      )
            end if

            call update_doy(doy, year)
        end do
    end do
    call logi("Initial crop condition set!")
end subroutine set_starting_crops

subroutine update_crop_status(temp_max, temp_min, latitude, dtbls_args, date, c, d, s_id, l_id, doy, c_ts)
    real(rk), intent(in) :: temp_max, temp_min, latitude
    real(rk), intent(in) :: dtbls_args(:)
    integer, intent(in) :: s_id, l_id, doy, c, d
    character(len=10), intent(in) :: date
    type(crop_time_series), intent(inout) :: c_ts

    real(rk) :: gdd, vern_days
    logical :: is_growing, sowing
    integer :: c_id

    ! Todo: define the difference between sowing and emergence. Is the crop "growing" right after sowing? Or is there a "germinating" stage?
    !   Consider defining a "status" variable that can alternate between bare - germinating - growing - senescing.
    !   This way e.g. irrigation can be triggered only when growing - excluding germination and senescence.

    if (size(land_db(l_id)%crop_ids) == 0 .or. all(land_db(l_id)%crop_ids == 0)) return ! this landuse doesn't allow crops to grow (c_ts remains as initialized: bare soil)

    gdd = c_ts%gdd(d-1,c)
    c_id = c_ts%id(d-1,c)
    vern_days = c_ts%vern_days(d-1,c)
    is_growing = c_ts%is_growing(d-1,c)

    ! Checks whether to sow or harvest the crop, updates c_ts and c_id accordingly
    call sow_and_harvest(is_growing, dtbls_args, d, c, date, l_id, doy, s_id, c_id, c_ts, sowing)
    if (c_id == 0) return ! leaves the subroutine if the soil became (or remained) bare
    if (sowing) then; c_ts%id(d,c) = c_id; return; end if ! Also leaves if the crop just got sown - todo: this is for consistency with v2, but is it the best way to deal with this? Consider reverting.

    ! Calculates the GDD gained today and updates the accumulated GDD accordingly
    ! (includes vernalization and photoperiod effect for certain crops)
    call update_gdd(c_id, temp_max, temp_min, doy, latitude, vern_days, gdd)

    ! Uses the new GDD value to determine the new kcb, LAI, height, root_z, ...
    call get_crop_growth_using_gdd(gdd, c_id, c_ts%lai(d,c), c_ts%kc_b(d,c), c_ts%height(d,c), &
                                  & c_ts%root_z(d,c), c_ts%cn_pheno(d,c)                      )

    ! Passes the remaining results of this subroutine to c_ts
    c_ts%id(d,c) = c_id
    c_ts%gdd(d,c) = gdd
    c_ts%vern_days(d,c) = vern_days
end subroutine update_crop_status

subroutine sow_and_harvest(is_growing, dtbls_args, d, c, date, l_id, doy, s_id, c_id, c_ts, sowing)
    logical, intent(in) :: is_growing
    real(rk), intent(in) :: dtbls_args(:)
    integer, intent(in) :: d, c, l_id, doy, s_id
    character(len=10), intent(in) :: date
    integer, intent(inout) :: c_id
    type(crop_time_series), intent(inout) :: c_ts

    logical, intent(out) :: sowing
    logical :: harvesting
    integer :: next_c_id
    call find_next_crop_id(l_id, doy, next_c_id)

    sowing = .false.; harvesting = .false.

    if (is_growing) then
        ! Crop is present --> decides whether to harvest it or not
        call consult_decision_table('harvest', dtbls_args, c, date, harvesting, c_id=c_id, s_id=s_id, next_c_id=next_c_id)
        if (harvesting) then
            !call calculate_yield() ?? todo: implement
            call set_baresoil(c_ts, day=d, cell=c)
            c_id = 0
        else if (.not. harvesting) then
            c_ts%is_growing(d,c) = .true.
        end if
    else
        ! No crop --> decides whether to sow the next one or not
        call consult_decision_table('sow', dtbls_args, c, date, sowing, c_id=next_c_id, s_id=s_id)
        if (sowing) then
            c_id = next_c_id
            c_ts%is_growing(d,c) = .true.
        else if (.not. sowing) then
            c_ts%is_growing(d,c) = .false.
        end if
    end if
end subroutine sow_and_harvest

subroutine update_gdd(c_id, temp_max, temp_min, doy, latitude, vern_days, gdd_cum)
    real(rk), intent(in) :: temp_max, temp_min, latitude
    integer, intent(in) :: c_id, doy
    real(rk), intent(inout) :: vern_days, gdd_cum
    real(rk) :: vern_k, photo_k, gdd_day, dlh, temp_ave

    ! For certain crops, checks and updates vernalization status
    if (crop_db(c_id)%does_vern)        then
        temp_ave = 0.5 * (temp_max + temp_min)
        call check_vernalization(temp_ave, crop_db(c_id)%vern_min_temp, crop_db(c_id)%vern_max_temp,  &
                                & crop_db(c_id)%vern_slope, crop_db(c_id)%vern_start_days, vern_days, &
                                & crop_db(c_id)%vern_end_days, crop_db(c_id)%vern_fact_start, vern_k  )
    else
        vern_k = 1._rk
    end if

    ! For certain crops, checks and updates photoperiod status
    if (crop_db(c_id)%photo_class /= 0) then
        dlh = get_daylight_hrs(doy, latitude)
        call check_photoperiod(dlh, crop_db(c_id)%photo_class, crop_db(c_id)%photo_min_hrs, &
                              & crop_db(c_id)%photo_max_hrs, photo_k                         )
    else
        photo_k = 1._rk
    end if

    ! Updates GDD
    gdd_day = calc_gdd(temp_max, temp_min, crop_db(c_id)%temp_base, crop_db(c_id)%temp_cutoff)
    gdd_cum = gdd_cum + (gdd_day * min(vern_k, photo_k))
end subroutine

! Todo: how would this work if measured data was present?
subroutine get_crop_growth_using_gdd(gdd, c_id, lai, kc_b, height, root_z, cn_pheno)
    integer, intent(in) :: c_id
    real(rk), intent(in) :: gdd
    real(rk), intent(out) :: lai, kc_b, height, root_z, cn_pheno

    lai    = interpolate_progression(gdd, crop_db(c_id)%gdd_prog(:), crop_db(c_id)%lai_prog(:))
    kc_b   = interpolate_progression(gdd, crop_db(c_id)%gdd_prog(:), crop_db(c_id)%kc_b_prog(:))
    height = interpolate_progression(gdd, crop_db(c_id)%gdd_prog(:), crop_db(c_id)%height_prog(:))
    !root_z = interpolate_progression(gdd, crop_db(c_id)%gdd_prog(:), crop_db(c_id)%root_z_prog(:))
    root_z = 1._rk ! todo! this is for v2 vs v3 testing! remove afterwards
    cn_pheno = merge(2, 1, kc_b >= maxval(crop_db(c_id)%kc_b_prog)) ! todo: eventually rework the cn_pheno system
    ! todo: add special cases for other variables if their table is present in crop_db, e.g.:
    ! if (any(crop_db(id)%fc_prog /= no_value)) fc = interpolate_progression(gdd, crop_db(id)%gdd_prog(:), crop_db(id)%fc_prog(:))

    ! Does not allow kcb to go below kcmin. Todo: consider changing logic elsewhere
    if (kc_b /= 0 .and. kc_b < pars%kc_min) then
        if (arg%verbose) then
            call logw('Estimated kcb ('//ftoa(kc_b)//') is below the minimum allowed ('//ftoa(pars%kc_min)//'). &
                     &kcb will be set equal to the minimum (can be edited the parameters file). Crop:'//itop(c_id))
        end if
        kc_b = pars%kc_min
    end if
end subroutine

! Snyder, R. (1985). Hand calculating degree days. Agricultural and Forest Meteorology, 35(1–4), 353–358. https://doi.org/10.1016/0168-1923(85)90095-4
pure function calc_gdd(t_max, t_min, t_base, t_cutoff) result(gdd)
    real(rk), intent(in) :: t_max, t_min
    real(rk), intent(in) :: t_base, t_cutoff
    real(rk) :: gdd, t_ave, gdd_low, gdd_up, amp, theta, phi

    gdd_low = 0; gdd_up = 0
    t_ave = 0.5 * (t_max + t_min)
    amp =    0.5 * (t_max - t_min) ! amplitude of the assumed sine wave that models the daily temperature curve

    if (t_min >= t_base .and. t_max <= t_cutoff) then
        gdd_low = t_ave - t_base
    else if (t_min < t_base .and. t_max <= t_cutoff .and. t_max > t_base) then
        theta = asin((t_base - t_ave) / amp)
        gdd_low = ((t_ave - t_base) * (pi / 2 - theta) + amp * cos(theta)) / pi
    else if (t_min >= t_base .and. t_max > t_cutoff .and. t_min < t_cutoff) then
        phi = asin((t_cutoff - t_ave) / amp)
        gdd_low = t_ave - t_base
        gdd_up = ((t_ave - t_cutoff) * (pi / 2 - phi) + amp * cos(phi)) / pi
    else if (t_min < t_base .and. t_max > t_cutoff) then 
        theta = asin((t_base - t_ave) / amp)
        phi = asin((t_cutoff - t_ave) / amp)
        gdd_low = ((t_ave - t_base) * (pi / 2 - theta) + amp * cos(theta)) / pi
        gdd_up = ((t_ave - t_cutoff) * (pi / 2 - phi) + amp * cos(phi)) / pi
    else if (t_min >= t_cutoff) then
        gdd_low = t_cutoff - t_base
    end if ! if t_max < t_base, gdd is 0 (low and up remain == 0)

    gdd = gdd_low - gdd_up
end function calc_gdd

! Knowing the progression of a variable vs that of GDD, interpolates the variable value at a given GDD
pure function interpolate_progression(gdd, gdd_prog, var_prog) result(var)
    real(rk), intent(in) :: gdd, gdd_prog(:), var_prog(:)
    real(rk) :: var
    integer :: i
    var = no_value

    ! Handles edge cases
    if (gdd <= gdd_prog(1)) then
        var = var_prog(1)
        return
    else if (gdd >= gdd_prog(size(gdd_prog))) then
        var = var_prog(size(var_prog))
        return
    end if

    ! Finds the interval for interpolation
    do i = 1, size(gdd_prog) - 1
        if (gdd >= gdd_prog(i) .and. gdd < gdd_prog(i+1)) then
            ! correct interval is found --> interpolates linearly between i and i+1
            var = var_prog(i) + (var_prog(i+1) - var_prog(i)) * (gdd - gdd_prog(i)) / (gdd_prog(i+1) - gdd_prog(i))
            return
        end if
    end do
end function interpolate_progression

! future: eventually, move to a system in which the model choses the next crop automatically based on a decision table - e.g. if autumn grain couldn't be sown, it will be sown in spring
subroutine find_next_crop_id(l_id, doy, next_id)
    integer, intent(in) :: l_id, doy
    integer, intent(out) :: next_id

    integer :: i, n_crops
    integer, allocatable :: id(:), distance(:)
    allocate(distance(size(land_db(l_id)%crop_ids)))
    allocate(id      (size(land_db(l_id)%crop_ids)))

    if (l_id < 1 .or. l_id > size(land_db)) then
        call loge('Invalid landuse ID:'//itop(l_id))
        call pause_and_stop
    end if

    n_crops = size(land_db(l_id)%crop_ids)
    if (n_crops == 0) then
        call loge('No crops found for landuse ID'//itop(l_id)//'when trying to choose the next crop to sow')
        call pause_and_stop
    end if

    ! Finds the crop whose SowDateMin is closest to the current doy !todo: is this method always error-proof?
    next_id = 0
    do i = 1, n_crops
        id(i) = land_db(l_id)%crop_ids(i)
        distance(i) = abs(crop_db(id(i))%sow_date_min - doy)
    end do

    next_id = id(minloc(distance, dim=1))
end subroutine find_next_crop_id

subroutine check_vernalization(temp_avg, temp_v_min, temp_v_max, v_slope, v_start, v_days, v_end, vern_k_min, vern_k)
    real(rk), intent(in) :: temp_avg, temp_v_min, temp_v_max, vern_k_min, v_slope
    integer, intent(in) :: v_start, v_end
    real(rk), intent(inout) :: v_days
    real(rk), intent(out) :: vern_k

    real(rk) :: v_today

    v_today = 0._rk
    ! Calculate vernalization contribution of the day
    ! PhD Thesis Anna Borghi: eq i-81 page 172
    if (temp_avg >= (temp_v_min - v_slope).and. temp_avg < temp_v_min) then
        v_today = 1._rk - (temp_v_min - temp_avg) / v_slope
    else if (temp_avg >= temp_v_min .and. temp_avg < temp_v_max) then
        v_today = 1._rk
    else if (temp_avg >= temp_v_max .and. temp_avg < (temp_v_max + v_slope)) then
        v_today = 1._rk - (temp_avg - temp_v_max) / v_slope
    end if

    v_days = v_days + v_today

    ! Calculate vernalization factor
    vern_k = vern_k_min + ((1._rk - vern_k_min) * (v_days - v_start)) / (v_end - v_start)
    if (v_days < v_start .or. v_days > v_end) vern_k = 1._rk
end subroutine

subroutine check_photoperiod(dlh, ph_class, photo_min_hrs, photo_max_hrs, ph_k)
    real(rk), intent(in) :: dlh, photo_min_hrs, photo_max_hrs
    integer, intent(in) :: ph_class
    real(rk), intent(out) :: ph_k
    ph_k = 1._rk

    if (ph_class == 1) then ! Long-day plants, PhD Thesis Anna Borghi: eq i-82 page 172
        if (dlh < photo_min_hrs) then
            ph_k = 0._rk
        else if (dlh > photo_max_hrs) then
            ph_k = 1._rk
        else if (dlh >= photo_min_hrs .and. dlh <= photo_max_hrs) then
            ph_k = (dlh - photo_min_hrs) / (photo_max_hrs - photo_min_hrs)
        end if

    else if (ph_class == 2) then ! Short-day plants, PhD Thesis Anna Borghi: eq i-83 page 172 (Corrected!!! see http://modeling.bsyse.wsu.edu/CS_Suite/cropsyst/manual/simulation/crop/photoperiod.htm)
        if (dlh > photo_min_hrs) then
            ph_k = 0._rk
        else if (dlh < photo_max_hrs) then
            ph_k = 1._rk !TODO: questa condizione annulla la precedente se daylength_ins > daylength_if. Aggiugere check?
        else if (dlh >= photo_max_hrs .and. dlh < photo_min_hrs) then
            ph_k = (photo_min_hrs - dlh) / (photo_min_hrs - photo_max_hrs)
        end if
    end if
end subroutine check_photoperiod

end module mod_crop