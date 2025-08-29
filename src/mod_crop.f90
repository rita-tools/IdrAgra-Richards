module mod_crop
use mod_databases, only: land_db, crop_db
use mod_utility, only: rk, pi, no_value, pause_and_stop, itoa, no_value_i
use mod_spacetime, only: get_daylight_hrs
use mod_decision_tables, only: consult_decision_table
use mod_settings, only: options
implicit none
private
public :: update_daily_pheno, initialize_crop_ts, crop_time_series

type crop_time_series ! (day of simulation, cell)
    logical, allocatable :: is_growing (:,:) ! whether a crop is currently growing in the cell
    integer, allocatable :: id (:,:)
    real(rk), allocatable :: gdd (:,:)       ! growing degree days
    real(rk), allocatable :: root_z (:,:)
    real(rk), allocatable :: kcb (:,:)
    real(rk), allocatable :: lai (:,:)
    real(rk), allocatable :: height (:,:)
    real(rk), allocatable :: cn_pheno (:,:)
    real(rk), allocatable :: vern_days (:,:) ! accumulated vernalization days
end type

contains

subroutine initialize_crop_ts(c_ts)
    type(crop_time_series), intent(out) :: c_ts

    allocate(c_ts%is_growing(options%sim_length, options%tot_cells))
    allocate(c_ts%id(options%sim_length, options%tot_cells))
    allocate(c_ts%gdd(options%sim_length, options%tot_cells))
    allocate(c_ts%root_z(options%sim_length, options%tot_cells))
    allocate(c_ts%kcb(options%sim_length, options%tot_cells))
    allocate(c_ts%lai(options%sim_length, options%tot_cells))
    allocate(c_ts%height(options%sim_length, options%tot_cells))
    allocate(c_ts%cn_pheno(options%sim_length, options%tot_cells))
    allocate(c_ts%vern_days(options%sim_length, options%tot_cells))

    c_ts%is_growing = .false.
    c_ts%id = no_value_i
    c_ts%gdd = no_value
    c_ts%root_z = no_value
    c_ts%kcb = no_value
    c_ts%lai = no_value
    c_ts%height = no_value
    c_ts%cn_pheno = no_value
    c_ts%vern_days = no_value
end subroutine initialize_crop_ts

subroutine update_daily_pheno(temp_max, temp_min, h_forecast,             &!<--weather
                            & c_id, gdd, root_z, kcb, lai, height, cn_pheno, is_growing, vern_days, &!<--crop
                            & s_id, h_pond, h_lyr,                                       &!<--soil
                            & l_id, doy, latitude                                                  )!<--other
    real(rk), intent(in) :: temp_max, temp_min, h_forecast, h_pond, latitude
    real(rk), intent(in) :: h_lyr(:)
    integer, intent(in) :: s_id, l_id, doy
    logical, intent(inout) :: is_growing
    integer, intent(inout) :: c_id
    real(rk), intent(inout) :: gdd, root_z, kcb, lai, height, cn_pheno, vern_days

    real(rk) :: gdd_day, vern_k, photo_k, dlh, temp_ave
    logical :: harvesting, sowing
    integer :: next_c_id
    real(rk), allocatable :: dtbl_arguments(:)

    if (size(land_db(l_id)%crop_ids) == 0) return ! this landuse doesn't allow crops to grow

    if (is_growing) then
        ! Crop is present --> decides whether to harvest the crop or not
        allocate(dtbl_arguments(4))
        dtbl_arguments = [real(doy, kind=rk), &
                         & gdd,               &
                         & h_pond,            &
                         & h_lyr(1),          &
                         & h_forecast         ]
        call consult_decision_table('harvest', dtbl_arguments, harvesting, c_id=c_id, s_id=s_id)
        if (harvesting) then
            !call calculate_yield() ?? todo: implement
            c_id = 0; gdd = 0; root_z = 0; kcb = 0; lai = 0; height = 0; cn_pheno = 0; is_growing = .false.
            return ! soil is now bare --> no further updates are needed today
        end if
    else
        ! No crop --> decides whether to sow the next one or not
        call find_next_crop_id(l_id, doy, next_c_id)
        allocate(dtbl_arguments(5))
        dtbl_arguments = [real(doy, kind=rk), &
                         & h_pond,            &
                         & h_lyr(1),          &
                         & h_forecast         ]
        call consult_decision_table('sow', dtbl_arguments, sowing, c_id=next_c_id, s_id=s_id)
        if (sowing) then
            c_id = next_c_id
            gdd = 0
        else
            return ! soil remains bare --> no further updates are needed today
        end if
    end if

    ! For certain crops, checks and updates vernalization status
    if (crop_db(c_id)%does_vern)        then
        temp_ave = 0.5 * (temp_max + temp_min)
        call check_vernalization(temp_ave, crop_db(c_id)%vern_min_temp, crop_db(c_id)%vern_max_temp,  &
                                & crop_db(c_id)%vern_slope, crop_db(c_id)%vern_start_days, vern_days, &
                                & crop_db(c_id)%vern_end_days, crop_db(c_id)%vern_fact_start, vern_k  ) ! todo: adapt original subroutine
    else
        vern_k = 1._rk
    end if

    ! For certain crops, checks and updates photoperiod status
    if (crop_db(c_id)%photo_class /= 0) then
        dlh = get_daylight_hrs(doy, latitude)
        call check_photoperiod(dlh, crop_db(c_id)%photo_class, crop_db(c_id)%photo_min_hrs, &
                              & crop_db(c_id)%photo_max_hrs, photo_k                         ) ! todo: adapt original subroutine
    else
        photo_k = 1._rk
    end if

    ! Updates GDD
    gdd_day = calc_gdd(temp_max, temp_min, crop_db(c_id)%temp_base, crop_db(c_id)%temp_cutoff)
    gdd = gdd + (gdd_day * vern_k * photo_k)

    ! Uses the new GDD value to determine new kcb, LAI, height, root_z, ...
    lai    = interpolate_progression(gdd, crop_db(c_id)%gdd_prog(:), crop_db(c_id)%lai_prog(:))
    kcb    = interpolate_progression(gdd, crop_db(c_id)%gdd_prog(:), crop_db(c_id)%kcb_prog(:))
    height = interpolate_progression(gdd, crop_db(c_id)%gdd_prog(:), crop_db(c_id)%height_prog(:))
    root_z = interpolate_progression(gdd, crop_db(c_id)%gdd_prog(:), crop_db(c_id)%root_z_prog(:))
    ! todo: add special cases for other variables (e.g. cn_pheno) if their table is present in crop_db, e.g.:
    ! if (any(crop_db(id)%fc_prog /= no_value)) fc = interpolate_progression(gdd, crop_db(id)%gdd_prog(:), crop_db(id)%fc_prog(:))
end subroutine update_daily_pheno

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
    do i = 1, size(gdd_prog)-1
        if (gdd >= gdd_prog(i) .and. gdd < gdd_prog(i+1)) then 
            ! correct interval is found --> interpolates linearly between i and i+1
            var = var_prog(i) + (var_prog(i+1) - var_prog(i)) * (gdd - gdd_prog(i)) / (gdd_prog(i+1) - gdd_prog(i))
            return
        end if
    end do
end function interpolate_progression

! todo: eventually, move to a system in which the model choses the next crop automatically based on a decision table - e.g. if autumn grain couldn't be sown, it will be sown in spring
! todo: modify logic to avoid unwanted order with short-cycle crops (e.g. orticulture)
subroutine find_next_crop_id(l_id, doy, next_id)
    integer, intent(in) :: l_id, doy
    integer, intent(out) :: next_id

    integer :: i, n_crops
    integer, allocatable :: id(:), distance(:)
    allocate(distance(size(land_db(l_id)%crop_ids)))
    allocate(id      (size(land_db(l_id)%crop_ids)))

    if (l_id < 1 .or. l_id > size(land_db)) then
        print *, 'Invalid landuse ID: ', itoa(l_id)
        call pause_and_stop
    end if

    n_crops = size(land_db(l_id)%crop_ids)
    if (n_crops == 0) then
        print *, 'No crops found for landuse ID: ', itoa(l_id)
        call pause_and_stop
    end if

    ! Finds the crop whose SowDateMin is closest to the current doy
    next_id = 0
    do i = 1, n_crops
        id(i) = land_db(l_id)%crop_ids(i)
        distance(i) = abs(crop_db(id(i))%sow_date_min - doy)
    end do

    next_id = id(minloc(distance, dim=1))
end subroutine find_next_crop_id

subroutine check_vernalization(t_ave, t_v_min, t_v_max, v_slope, v_start, v_days, v_end, vern_k_min, vern_k)
    real(rk), intent(in) :: t_ave, t_v_min, t_v_max, vern_k_min, v_slope
    integer, intent(in) :: v_start, v_end
    real(rk), intent(inout) :: v_days
    real(rk), intent(out) :: vern_k

    real(rk) :: v_today

    v_today = 0._rk
    ! Calculate vernalization contribution of the day
    ! PhD Thesis Anna Borghi: eq i-81 page 172
    if (t_ave >= (t_v_min - v_slope).and. t_ave < t_v_min) then
        v_today = 1 - (t_v_min - t_ave) / v_slope
    else if (t_ave >= t_v_min .and. t_ave < t_v_max) then
        v_today = 1.
    else if (t_ave >= t_v_max .and. t_ave < (t_v_max + v_slope)) then
        v_today = 1 - (t_ave - t_v_max) / v_slope
    end if

    v_days = v_days + v_today

    ! Calculate vernalization factor
    vern_k = vern_k_min + ((1 - vern_k_min) * (v_days - v_start)) / (v_end - v_start)
    if (v_days < v_start .or. v_days > v_end) vern_k = 1._rk
end subroutine

subroutine check_photoperiod(dlh, ph_class, photo_min_hrs, photo_max_hrs, ph_k)
    real(rk), intent(in) :: dlh, photo_min_hrs, photo_max_hrs
    integer, intent(in) :: ph_class
    real(rk), intent(out) :: ph_k

    ph_k = 1. ! photoperiod factor
    if (ph_class == 1) then ! Long-day plants, PhD Thesis Anna Borghi: eq i-82 page 172
        if (dlh < photo_min_hrs) then
            ph_k = 0.
        else if (dlh > photo_max_hrs) then
            ph_k = 1.
        else if (dlh >= photo_min_hrs .and. dlh <= photo_max_hrs) then
            ph_k = (dlh - photo_min_hrs) / (photo_max_hrs - photo_min_hrs)
        end if
    end if

    if (ph_class == 2) then ! Short-day plants, PhD Thesis Anna Borghi: eq i-83 page 172 (Corrected!!! see http://modeling.bsyse.wsu.edu/CS_Suite/cropsyst/manual/simulation/crop/photoperiod.htm)
        if (dlh > photo_min_hrs) then
            ph_k = 0
        else if (dlh < photo_max_hrs) then
            ph_k = 1 !TODO: questa condizione annulla la precedente se daylength_ins > daylength_if. Aggiugere check?
        else if (dlh >= photo_max_hrs .and. dlh < photo_min_hrs) then
            ph_k = (photo_min_hrs - dlh) / (photo_min_hrs - photo_max_hrs)
        end if
    end if
end subroutine check_photoperiod

end module mod_crop