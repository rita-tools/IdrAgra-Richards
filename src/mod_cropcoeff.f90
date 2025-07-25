!todo: eventually rename (mod_crop_ts?)
module mod_cropcoeff
use mod_databases, only: crop_properties_database, land_db, crop_db
use mod_utility, only: rk, pi, no_value, add_padding, get_moving_mean, cumsum, fillMissingK, fillMissingL, mean, &
                     & pause_and_stop, itoa
use mod_spacetime, only: date, add_days, get_daylight_hrs, is_leap
use mod_weather, only: weather_time_series
use mod_settings, only: options, params
implicit none
private
public :: launch_cropcoeff, crop_time_series

type crop_time_series ! (day of simulation, cell)
    integer, allocatable :: id (:,:)
    real(rk), allocatable :: root_z (:,:)
    real(rk), allocatable :: kcb (:,:)
    real(rk), allocatable :: lai (:,:)
    real(rk), allocatable :: height (:,:)
    real(rk), allocatable :: cn_pheno (:,:)
end type

contains

subroutine launch_cropcoeff (weather, land_ids, latitude, crop_ts)
    integer, intent(in) :: land_ids(:)
    real(rk), intent(in) :: latitude(:)
    type(weather_time_series), intent(in) :: weather ! structure: weather%variable(dos, cell)
    type(crop_time_series), intent(out) :: crop_ts

    type(date) :: start_date
    real(rk) :: kc_min
    real(rk), allocatable :: temp_max(:), temp_min(:), hum_min(:), wind(:)
    real(rk), allocatable :: gdd(:), lai(:), hc(:), kcb(:), sr(:), ky(:), cn(:), fc(:), r_stress(:)
    integer, allocatable :: id(:)
    logical, allocatable :: is_growing(:)
    integer :: pad, mov_mean_width = 5, i, ordinal, db_id, crops_n, tot_cells, sim_length ! todo: actually read window and mov_mean_width from somewhere
    type(date) :: st_dt
    type(crop_properties_database), allocatable :: crop_par(:)

    tot_cells = options%tot_cells
    sim_length = options%sim_length
    start_date = options%start_date
    kc_min = params%kc_min

    pad = merge(366, 365, is_leap(start_date%year))
    allocate (temp_max(sim_length + 2*pad), temp_min(sim_length + 2*pad), hum_min(sim_length + 2*pad), wind(sim_length + 2*pad))
    allocate (crop_ts%root_z(sim_length, tot_cells), crop_ts%kcb(sim_length, tot_cells), crop_ts%id(sim_length, tot_cells),     &
            & crop_ts%height(sim_length, tot_cells), crop_ts%lai(sim_length, tot_cells), crop_ts%cn_pheno(sim_length, tot_cells))

    do i=1, tot_cells

        ! Temporarily extends weather time series (at both ends) and start date (start only). Allows to:
        ! 1. sow a crop before the start of the simulation
        ! 2. have valid temperature moving means even for start/end days
        ! Note that padding is removed from the time series at the end of the subroutine - it's only for internal purposes.
        st_dt = add_days(start_date, - pad)
        temp_max(:) = add_padding(weather%temp_max(:,i), pad)
        temp_min(:) = add_padding(weather%temp_min(:,i), pad)
        hum_min(:)  = add_padding(weather%hum_min(:,i),  pad)
        wind(:)     = add_padding(weather%wind(:,i),     pad)

        ! Allows crop parameters to be called using the crop's position in the yearly rotation of this cell
        ! Note that this way of passing crop parameters is not consistent with the rest of the code,
        ! , but allowed to keep computeCropSeq_v4 (almost) unchanged from the original CropCoeff v4 code.
        if (allocated(land_db(land_ids(i))%crop_ids)) then
            crops_n = size(land_db(land_ids(i))%crop_ids)
            allocate (crop_par(crops_n))
            do ordinal = 1, crops_n
                db_id = land_db(land_ids(i))%crop_ids(ordinal)
                if (db_id < 1 .or. db_id > size(crop_db)) then
                    print *, 'Invalid db_id: ', db_id
                else
                    crop_par(ordinal) = crop_db(db_id)
                end if
            end do
        else
            print *, 'Error - landuse with ID ', itoa(land_ids(i)), " does not have any crop_ids allocated &
                     &(or doesn't exist). Please doublecheck the landuse database."
            call pause_and_stop
        end if

        call computeCropSeq_v4(latitude(i), st_dt, temp_max, temp_min, hum_min, wind, mov_mean_width, crop_par &!<-- input
                              & , id, gdd, is_growing, lai, hc, kcb, sr, ky, cn, fc, r_stress                  )!<-- output

        ! todo: verify if there are any missing values (here v4 fills again, but should be redundant as its done in computeCropSeq_v4)

        ! Makes sure all data is 0 when crop is not growing - todo: check if this is needed
        gdd = gdd *       merge(1._rk, 0._rk, is_growing)
        lai = lai *       merge(1._rk, 0._rk, is_growing)
        hc = hc *         merge(1._rk, 0._rk, is_growing)
        kcb = kcb *       merge(1._rk, 0._rk, is_growing)
        sr = sr *         merge(1._rk, 0._rk, is_growing)
        ky = ky *         merge(1._rk, 0._rk, is_growing)
        cn = cn *         merge(1._rk, 0._rk, is_growing)
        fc = fc *         merge(1._rk, 0._rk, is_growing)
        r_stress=r_stress*merge(1._rk, 0._rk, is_growing)

        where (kcb < kc_min) kcb = kc_min ! %PS% added to avoid some problems in exposed fraction calculation. todo: Consider changing logic elsewhere

        ! Removes the padding period
            ! These variables are currently used in the code
        crop_ts%id(:,i)       = id (1+pad:sim_length+pad)
        crop_ts%lai(:,i)      = lai(1+pad:sim_length+pad)
        crop_ts%kcb(:,i)      = kcb(1+pad:sim_length+pad)
        crop_ts%root_z(:,i)   = sr (1+pad:sim_length+pad)
        crop_ts%cn_pheno(:,i) = cn (1+pad:sim_length+pad)
        crop_ts%height(:,i)   = hc (1+pad:sim_length+pad)

            ! These variables are not used in the code (yet)
        !crop_ts%ky(:,i) = ky(1+window:sim_length+window)
        !crop_ts%fc(:,i) = fc(1+window:sim_length+window)
        !crop_ts%r_stress(:,i) = r_stress(1+window:sim_length+window)
        !crop_ts%is_growing(:,i) = is_growing(1+window:sim_length+window)
        !crop_ts%gdd(:,i) = gdd(1+window:sim_length+window)

        ! todo: eventually move to a flags-based system so that only the user-selected series are computed;
        ! the remaining ones are to be read in input. E.g. if lai/fc/height is inferred from satellite data...

        deallocate(crop_par) ! its size (n of crops for the year in this cell) changes each loop, so it makes sense to deallocate manually.
                             ! on the other hand, time series keep the same size so they are deallocated automatically at the end of the subroutine.
    end do
end subroutine ! --> back to mod_initialization!

! Taken from CropCoeff v4 with minor edits.
!   1- Uses weather+crop_par to determine crop sowing+harvest dates throughout the years
!   2- Calculates GDD accumulation
!   3- Uses GDD to write crop time series (populates crop_ts%kcb, crop_ts%lai, ...)
subroutine computeCropSeq_v4(latitude, start_date, temp_max, temp_min, hum_min, wind, mov_mean_width, crop_par &!<-- input
                           & , cropsOverYear, T_GDD_corr, is_growing, lai, hc, kcb, sr, ky, cn, fc, r_stress   )!<-- output
    real(rk), intent(in) :: latitude
    type(date), intent(in) :: start_date
    real(rk), intent(in), dimension(:) :: temp_max, temp_min, hum_min, wind
    integer, intent(in) :: mov_mean_width
    type(crop_properties_database), intent(in), dimension(:) :: crop_par
    integer, intent(out), dimension(:), allocatable :: cropsOverYear
    logical, intent(out), dimension(:), allocatable:: is_growing
    real(rk), intent(out), dimension(:), allocatable :: T_GDD_corr, lai, hc,kcb, sr, ky, cn, fc, r_stress

    integer :: nOfDays, i, c, s, e, timeSpan, harvestGDDIdx
    integer, dimension(:), allocatable :: sow_dates, harvest_dates, DoY, rows
    real(rk) :: maxGDD
    real(rk), dimension(:), allocatable :: Tave, dlh, Tmax_sub, Tmin_sub, Tave_sub, DLH_sub
    real(rk), dimension(:), allocatable :: T_GDD_sub, GDD_cum_sub, T_GDD_corr_sub, VF_sub, PF_sub
    real(rk), dimension(:), allocatable :: parGDD, parKcb, parLAI, parHc, parSr, parKy, parCNvalue, parFc, par_r_stress

    nOfDays = size(temp_max)
    call calculateDoY(start_date, nOfDays, DoY)

    ! make a list of crops in field
    allocate(cropsOverYear(nOfDays), T_GDD_corr(nOfDays), is_growing(nOfDays))
    allocate(lai(nOfDays), hc(nOfDays), kcb(nOfDays), sr(nOfDays), ky(nOfDays), cn(nOfDays), fc(nOfDays), r_stress(nOfDays))
    is_growing = .false.
    cropsOverYear = 0
    T_GDD_corr = 0.
    lai = no_value; hc = no_value; kcb = no_value; sr = no_value
    ky = no_value; cn = no_value; fc = no_value; r_stress = no_value

    ! calculates temperature moving mean
    Tave = 0.5 * (temp_max + temp_min)
    Tave = get_moving_mean(Tave, mov_mean_width)

    ! calculate daylength
    dlh = get_daylight_hrs(DoY, latitude)

    ! for each crop in cropsequence
    do c=1, size(crop_par)
        ! make the params with multiple harvest
        parGDD      = repeat_par(crop_par(c)%gdd_prog,    crop_par(c)%harv_n_max, .true.) !<-- behaves differently because it's a cumulated time series
        parKcb      = repeat_par(crop_par(c)%kcb_prog,    crop_par(c)%harv_n_max, .false.)
        parLAI      = repeat_par(crop_par(c)%lai_prog,    crop_par(c)%harv_n_max, .false.)
        parHc       = repeat_par(crop_par(c)%height_prog, crop_par(c)%harv_n_max, .false.)
        parSr       = repeat_par(crop_par(c)%root_z_prog, crop_par(c)%harv_n_max, .false.)
        parKy       = repeat_par(crop_par(c)%ky_prog,     crop_par(c)%harv_n_max, .false.)
        parCNvalue  = repeat_par(crop_par(c)%cn_prog,     crop_par(c)%harv_n_max, .false.)
        parFc       = repeat_par(crop_par(c)%fc_prog,     crop_par(c)%harv_n_max, .false.)
        par_r_stress= repeat_par(crop_par(c)%r_stress,    crop_par(c)%harv_n_max, .false.)

        maxGDD = maxval(parGDD)

        ! select the period for sowing and harvesting
        sow_dates = find_sow_dates(Tave, DoY, crop_par(c)%sow_date_min, crop_par(c)%sow_delay_max, &
                                    & crop_par(c)%sow_temp, crop_par(c)%does_vern)
        harvest_dates = find_harvest_dates(DoY, crop_par(c)%harv_date_max, sow_dates)

        do i=1,size(sow_dates)
            ! "sow" and assign crop id
            s = sow_dates(i)
            e = harvest_dates(i)

            if ((s == 0) .or. (e == 0)) then
                exit ! no crop found
            end if

            if (e>nOfDays) then
                print *, 'MaxHarvestIndex greater than maximum number of days'
                e=nOfDays
            end if
            ! TODO: check when s<e

            if (s>e) exit

            timeSpan = e-s+1

            ! set crop
            cropsOverYear(s:e) = crop_par(c)%id
            is_growing(s:e) = .true.

            ! mark previous day to make field free
            if (crop_par(c)%crops_overlap>0) then
                is_growing(s-crop_par(c)%crops_overlap:s-1) = .false.
            end if

            ! check if there is enough time from the previous crop
            if ((crop_par(c)%crops_overlap>0).and.(crop_par(c)%crops_overlap<s)) then
                ! check id s is one
                cropsOverYear(s-crop_par(c)%crops_overlap:s-1) = 0.
            end if

            ! make a subset of variable
            if (ALLOCATED(Tmax_sub)) then
                ! clear arrays
                deallocate(Tmax_sub,Tmin_sub,Tave_sub,DLH_sub, PF_sub, VF_sub)
            end if

            allocate(Tmax_sub(timeSpan),Tmin_sub(timeSpan),Tave_sub(timeSpan),DLH_sub(timeSpan),&
                            VF_sub(timeSpan),PF_sub(timeSpan))

            Tmax_sub = temp_max(s:e)
            Tmin_sub = temp_min(s:e)
            Tave_sub = Tave(s:e)
            DLH_sub = dlh(s:e)

            VF_sub = 1.0
            PF_sub = 1.0

            call calculateGDD(Tmax_sub, Tmin_sub, &
                                        crop_par(c)%temp_base, crop_par(c)%temp_cutoff, &
                                        T_GDD_sub)

            ! Corrects GDD for vernalization and photoperiod
            if (crop_par(c)%does_vern) then
                CALL vernalization(Tave_sub, crop_par(c)%vern_min_temp, crop_par(c)%vern_max_temp,&
                                            crop_par(c)%vern_slope, crop_par(c)%vern_start_days, &
                                            crop_par(c)%vern_end_days, crop_par(c)%vern_fact_start, &
                                            VF_sub)
            end if
            if (crop_par(c)%photo_class > 0) then
                CALL photoperiod(DLH_sub, &
                                            crop_par(c)%photo_class, crop_par(c)%photo_min_hrs, crop_par(c)%photo_max_hrs,&
                                            PF_sub)
            end if
            T_GDD_corr_sub = T_GDD_sub * min(VF_sub, PF_sub)

            GDD_cum_sub = cumsum(T_GDD_corr_sub)  ! PhD Thesis Anna Borghi: eq i-85 page 173

            ! limit cumulative GDD to the maximum just before harvesting
            where (GDD_cum_sub>maxGDD)
                GDD_cum_sub =maxGDD
            end where

            rows =  findloc(GDD_cum_sub, maxGDD)
            if (size(rows)>0) then
                harvestGDDIdx = rows(1)
                if (harvestGDDIdx>0) GDD_cum_sub(harvestGDDIdx+1:) = 0. ! after harvest (maxGDD obtained), set GDD to zero
            end if

            T_GDD_corr(s:e)=GDD_cum_sub

            ! print *, '*** Assign LAI ***'
            lai(s:e) = computeParamsDistro_v4(GDD_cum_sub, parGDD, parLAI)
            lai(s:e) = fillMissingL(lai(s:e))
            if ((s-1)>0) lai(s-1) = minval(parLAI)
            if ((e+1)<nOfDays) lai(e+1) = minval(parLAI)

            ! print *, '*** Assign Hc ***'
            hc(s:e) = computeParamsDistro_v4(GDD_cum_sub, parGDD, parHc)
            hc(s:e) = fillMissingL(hc(s:e))
            if ((s-1)>0) hc(s-1) = minval(parHc)
            if ((e+1)<nOfDays) hc(e+1) = minval(parHc)

            ! todo: make it so that kcb can't go below kc_min (0,15-0,20; used in covered fraction calculation)
            ! print *, '*** Assign Kcb ***'
            kcb(s:e) = computeParamsDistro_v4(GDD_cum_sub, parGDD, parKcb)
            if (crop_par(c)%kcb_needs_adj) kcb(s:e) = adjust_kcb(kcb(s:e),hum_min(s:e), wind(s:e), hc(s:e)) !kcb adjustment!
            kcb(s:e) = fillMissingL(kcb(s:e))
            if ((s-1)>0) kcb(s-1) = minval(parKcb)
            if ((e+1)<nOfDays) kcb(e+1) = minval(parKcb)
            
            ! print *, '*** Assign Sr ***'
            sr(s:e) = computeParamsDistro_v4(GDD_cum_sub, parGDD, parSr)
            sr(s:e) = fillMissingL(sr(s:e))
            if ((s-1)>0) sr(s-1) = minval(parSr)
            if ((e+1)<nOfDays) sr(e+1) = minval(parSr)

            ! print *, '*** Assign Ky ***'
            ky(s:e) = computeParamsDistro_v4(GDD_cum_sub, parGDD, parKy)
            ky(s:e) = fillMissingL(ky(s:e))
            if ((s-1)>0) ky(s-1) = minval(parKy)
            if ((e+1)<nOfDays) ky(e+1) = minval(parKy)

            ! print *, '*** Assign CN ***'
            cn(s:e) = computeParamsDistro_v4(GDD_cum_sub, parGDD, parCNvalue)
            cn(s:e) = fillMissingK(cn(s:e))
            if ((s-1)>0) cn(s-1) = minval(parCNvalue)
            if ((e+1)<nOfDays) cn(e+1) = minval(parCNvalue)

            ! print *, '*** Assign fc ***'
            fc(s:e) = computeParamsDistro_v4(GDD_cum_sub, parGDD, parFc)
            fc(s:e) = fillMissingL(fc(s:e))
            if ((s-1)>0) fc(s-1) = minval(parFc)
            if ((e+1)<nOfDays) fc(e+1) = minval(parFc)

            ! print *, '*** Assign r_stress ***'
            r_stress(s:e) = computeParamsDistro_v4(GDD_cum_sub, parGDD, par_r_stress)
            r_stress(s:e) = fillMissingL(r_stress(s:e))
            if ((s-1)>0) r_stress(s-1) = minval(par_r_stress)
            if ((e+1)<nOfDays) r_stress(e+1) = minval(par_r_stress)
        end do
    end do
end subroutine

function computeParamsDistro_v4(T_GDD_corr, GDDList, pValueList) result(parValues)
    real(rk), dimension(:), intent(in) :: T_GDD_corr
    real(rk), dimension(:), intent(in) :: GDDList, pValueList
    real(rk), dimension(:), allocatable :: parValues
    integer, dimension(:), allocatable :: gddTest, infPoints, idx
    real(rk) :: gdd, pValue, maxGDD
    INTEGER i, j, n, maxGDDIdx

    n = size(T_GDD_corr)
    allocate(gddTest(n), infPoints(n), parValues(n))

    parValues = no_value
    
    do i=1, size(GDDList)
        gdd = GDDList(i)
        pValue = pValueList(i)

        ! mark param inflection points; this method forces to the first T_GDD that meets gdd
        gddTest = 0
        where (T_GDD_corr >= gdd)
            gddTest = 1
        end where

        infPoints = 0
        infPoints(2:n) = gddTest(2:n) - gddTest(1:n-1)
        ! manually set first value
        if (T_GDD_corr(1)>=gdd) infPoints(1) = 1.0
        
        !infPoints(n)=gddTest(n)
        ! get ascendent points
        idx = pack([(i,i=1,n)],infPoints == 1._rk,[(0,i=1,n)])
        do j=1,size(idx)
            if (idx(j) == 0) then
                exit
            end if
            if (parValues(idx(j)) == no_value) then
                parValues(idx(j)) = pValue
            else
                ! assign param to the following value
                if (idx(j)<n) parValues(idx(j)+1) = pValue
            end if
        end do
    end do
    
    maxGDD = maxval(T_GDD_corr)
    idx = pack([(i,i=1,n)],T_GDD_corr==maxGDD,[(0,i=1,n)])
    
    if (size(idx)==0) then
        print *, 'Idx is zero'
        !print*,'Max GDD value: ',maxGDD
        !print*,'Max GDD value recalc: ',maxval(T_GDD_corr)
    end if

    maxGDDIdx = idx(1)
    ! print *, 'Max GDD index: '//trim(intToStr(maxGDDIdx)))
    ! print *, 'Value at max GDD: '//trim(ftoa(parValues(maxGDDIdx))))

    ! assign interpolated value to the last -1
    if (parValues(maxGDDIdx)==no_value) then
        parValues(maxGDDIdx) =getValue(GDDList,pValueList,maxGDD)
        ! print *, 'Assigned interpolated value: '//trim(ftoa(parValues(maxGDDIdx))))
    end if

    ! Set first value (sowing) required for interpolation
    ! value set to the minimum value of the parameter
    if (parValues(1) == no_value) parValues(1) =  minval(pValueList)
    ! Set value after harvest (value need to be at the minimum the day after harvest)
    ! value set to the minimum value of the parameter
    if (maxGDDIdx < n) then
        parValues(maxGDDIdx+1) = minval(pValueList)
    end if
    ! Set last value of the series
    ! value set to the minimum value of the parameter
    if (parValues(n) == no_value) parValues(n) =  minval(pValueList) 
end function

pure function getValue(x,y,xTarget)result(yTarget)
    real(rk), intent(in) :: x(:), y(:)
    real(rk), intent(in) :: xTarget
    real(rk) :: yTarget

    real(rk) :: m,q
    integer :: i, eIdx, sIdx

    yTarget = no_value
    do i=1,size(x)-1
        sIdx = i
        eIdx = i+1
        if ((xTarget>x(sIdx)).and.(xTarget<x(eIdx))) then
            m = (y(eIdx)-y(sIdx))/(x(eIdx)-x(sIdx))
            q = y(sIdx)-m*x(sIdx)
            yTarget = m*xTarget+q
        end if
    end do
end function

! From cropCoeff v4. Used to calculate the day of year (DoY) for each day of the simulation, starting from a given date.
subroutine calculateDoY(startDate, nOfDays, nOfDay)
    type(date), intent(in) :: startDate
    integer, intent(in) :: nOfDays
    integer, dimension(:), allocatable :: nOfDay
    integer :: i, nOfFirstDay, year

    allocate(nOfDay(nOfDays))
    nOfFirstDay = dayRank(startDate, .false.)
    year = startDate%year

    do i=1, nOfDays
        nOfDay(i) = nOfFirstDay
        nOfFirstDay = nOfFirstDay+1
        if ((is_leap(year) .and. nOfFirstDay>366) .or. (.not. is_leap(year) .and. (nOfFirstDay>365))) then
            ! end of year, reset counter
            nOfFirstDay = 1
            year = year+1
        end if
    end do
end subroutine
function dayRank(aDate, fromEnd) RESULT(numOfDay)
    ! calculate the rank in the year of the input date
    type(date) :: aDate
    integer :: numOfDay
    integer :: i
    integer,dimension(12) :: days_in_month
    logical :: fromEnd

    numOfDay = 0

    days_in_month = [31,28,31,30,31,30,31,31,30,31,30,31]
    do i=1,aDate%month-1
        numOfDay = numOfDay + days_in_month(i)
    end do

    numOfDay = numOfDay + aDate%day

    if (fromEnd .eqv. .true.) then
        numOfDay = 365-numOfDay
        if (is_leap(aDate%year) .eqv. .true.) then
            numOfDay = numOfDay+1
        end if
    end if
end function dayRank

! From cropCoeff v4.
function find_sow_dates(Tave,DoY,minSowingDate,sowingDelay,T_sowing,isWinterCrop) result(sowingDateIdx)
    REAL(rk), dimension(:), intent(in) :: Tave
    INTEGER, dimension(:), intent(in) :: DoY
    INTEGER, intent(in) :: minSowingDate,sowingDelay
    REAL(rk), intent(in) :: T_sowing
    Logical, intent(in) :: isWinterCrop
    integer :: s, e, i, j, n
    integer, dimension(:), allocatable :: testTemp, rows, sowingDateIdx

    ! select all potential sowing days (the number is the same that respects the condition)
    rows = pack([(i,i=1,size(DoY))], DoY==minSowingDate,[(0,i=1,size(DoY))])

    n = size(rows)
    allocate(sowingDateIdx(n))
    sowingDateIdx = 0

    do j=1,n
        ! select a window for sowing
        s = rows(j)
        if (s ==0) exit
        e = s+sowingDelay

        ! check temperature
        testTemp = pack([(i,i=1,sowingDelay)], Tave(s:e)>=T_sowing,[(0,i=1,sowingDelay)])

        ! add negative control to prevent unrealistic results
        if (sum(testTemp)<=0) then
            ! no temperature condition to sow, assign default
            if (isWinterCrop) then
                sowingDateIdx(j) = s
            else
                sowingDateIdx(j) = e
            end if
        else
            ! get the first useful day
            sowingDateIdx(j) = s+testTemp(1)-1
        end if

        ! deallocate pack array to clear assigned space
        deallocate(testTemp)
    end do
end function find_sow_dates

! From cropCoeff v4.
function find_harvest_dates(DoY, maxHarvestDate, sowIndex) result(maxHarvestIndex)
    ! find max harvest date in doy
    integer, dimension(:), intent(in) :: DoY, sowIndex
    integer, intent(in) :: maxHarvestDate
    integer, dimension(:), allocatable :: rows, maxHarvestIndex
    integer :: i, j, n
    ! select all potential harvest days (the number is the same that respects the condition)
    rows = pack([(i,i=1,size(DoY))], DoY==maxHarvestDate,[(0,i=1,size(DoY))])

    n = size(rows)
    allocate(maxHarvestIndex(size(sowIndex)))
    maxHarvestIndex = size(DoY)

    i = 1
    do j=1, n
        ! check index
        if (rows(j)>sowIndex(i)) then
            maxHarvestIndex(i) = rows(j)
            i=i+1
        end if
    end do
end function

! From cropCoeff v4.
subroutine calculateGDD(Tmax, Tmin, Tdaybase, Tcutoff,T_GDD)
    real(rk), dimension(:), Intent(in) :: Tmax, Tmin
    real(rk), intent(in) :: Tdaybase, Tcutoff
    real(rk), dimension(:), allocatable, Intent(OUT) :: T_GDD
    real(rk), dimension(lbound(Tmax,dim=1):ubound(Tmax,dim=1)) :: Tave, T_GDD_low, T_GDD_up, W, theta2, phi3, theta4, phi4
    logical, dimension(lbound(Tmax,dim=1):ubound(Tmax,dim=1)) :: i1, i2, i3, i4, i5

    ! New version: sine wave
    Tave = 0.5*(Tmax+Tmin)
    T_GDD_low=0
    T_GDD_up = 0
    W = 0.5*(Tmax - Tmin)
    i1 = (Tmin >= Tdaybase).and.(Tmax <= Tcutoff)
    i2 = (Tmin < Tdaybase).and.(Tmax <= Tcutoff).and.(Tmax > Tdaybase)
    i3 = (Tmin >= Tdaybase).and.(Tmax > Tcutoff).and.(Tmin < Tcutoff)
    i4 = (Tmin < Tdaybase).and.(Tmax > Tcutoff)
    i5 = (Tmin >= Tcutoff)
    ! i6: both Tmax and Tmin are < Tcutoff -> no heat units accumulation (matrix already initialized to zero)

    where (i1)
        T_GDD_low = Tave - Tdaybase
    end where
    where (i2)
        theta2 = asin((Tdaybase - Tave)/ W)
        T_GDD_low = ((Tave - Tdaybase)* (pi / 2 - theta2) + W* cos(theta2))/ pi
    end where
    where(i3)
        phi3 = asin((Tcutoff - Tave) / W)
        T_GDD_low = Tave - Tdaybase
        T_GDD_up = ((Tave - Tcutoff) * (pi / 2 - phi3) + W* cos(phi3))/ pi
    end where
    where(i4)
        theta4 = asin((Tdaybase - Tave)/ W)
        phi4 = asin((Tcutoff - Tave)/ W)
        T_GDD_low = ((Tave - Tdaybase)* (pi / 2 - theta4) + W* cos(theta4))/ pi
        T_GDD_up = ((Tave - Tcutoff) * (pi / 2 - phi4) + W* cos(phi4))/ pi
    end where
    where(i5)
        T_GDD_low = Tcutoff - Tdaybase
    end where

    T_GDD = T_GDD_low - T_GDD_up
end subroutine

! From cropCoeff v4.
function repeat_par(a, n, cumulative) result(r)
    real(rk), intent(in) :: a(:)
    integer, intent(in) :: n
    logical, intent(in) :: cumulative ! true in the case of GDD
    real(rk), allocatable :: r(:)
    integer :: i, s, e, nOfElem
    real(rk) :: valToAdd

    nOfElem = size(a, DIM=1)
    allocate(r(nOfElem*n))

    r = 0.0; valToAdd = 0.0

    do i=1,n
        if (cumulative) then
            valToAdd = maxval(r, DIM = 1)
        end if
        s = 1+(i-1)*nOfElem
        e = s+nOfElem-1
        r(s:e) = a(1:nOfElem)+valToAdd
    end do
end function

! From cropCoeff v4.
subroutine vernalization(Tave, Tv_min, Tv_max, Vslope, Vstart, Vend, VFmin,VF)
    real(rk), dimension(:), Intent(in) :: Tave
    real(rk) :: Tv_min, Tv_max, VFmin, Vslope
    integer :: Vstart, Vend
    real(rk), dimension(:), allocatable :: VDsum
    real(rk), dimension(size(Tave,dim=1)), Intent(OUT) :: VF
    real(rk), dimension(size(Tave,dim=1)) :: Veff

    Veff = 0. ! vernalization contribution of the day
    ! Calculate vernalization contribution of the day
    ! PhD Thesis Anna Borghi: eq i-81 page 172
    where ((Tave >= (Tv_min - Vslope)).and.(Tave < Tv_min))
        Veff = 1 - (Tv_min - Tave) / Vslope
    end where

    where ((Tave >= Tv_min).and.(Tave < Tv_max))
        Veff = 1.
    end where

    where ((Tave >= Tv_max) .and. (Tave < (Tv_max + Vslope)))
        Veff = 1 - (Tave - Tv_max) / Vslope
    end where

    ! Calculate sum of accumulated vernalization days
    allocate(VDsum(size(Veff)))
    VDsum = cumsum(Veff) ! sum of the currently accumulated vernalization days

    ! Calculate  vernalization factor
    VF = VFmin + ((1 - VFmin) * (VDsum - Vstart)) / (Vend - Vstart)
    where (VDsum < Vstart)
        VF = 1
    end where

    where (VDsum > Vend)
        VF = 1
    end where
end subroutine

! From cropCoeff v4.
subroutine photoperiod(DLH, ph_r, daylength_if, daylength_ins,PF)
    real(rk), dimension(:), Intent(in) :: DLH
    real(rk),intent(in):: daylength_if,daylength_ins
    integer, intent(in) :: ph_r
    real(rk), dimension(size(DLH,dim=1)), intent(out) :: PF

    PF = 1. ! photoperiod factor
    if (ph_r == 1) then  ! Long-day plants, PhD Thesis Anna Borghi: eq i-82 page 172
        where (DLH < daylength_if)
            PF = 0.
        elsewhere (DLH > daylength_ins)
            PF = 1.
        elsewhere ((DLH >= daylength_if).and.(DLH <= daylength_ins))
            PF = (DLH - daylength_if) / (daylength_ins - daylength_if)
        end where
    end if

    if (ph_r == 2) then  ! Short-day plants, PhD Thesis Anna Borghi: eq i-83 page 172 (Corrected!!! see http://modeling.bsyse.wsu.edu/CS_Suite/cropsyst/manual/simulation/crop/photoperiod.htm)
        where (DLH > daylength_if)
            PF = 0
        elsewhere (DLH < daylength_ins)
            PF = 1 !TODO: questa condizione annulla la precedente se daylength_ins > daylength_if. Aggiugere check?
        elsewhere ((DLH >= daylength_ins).and.(DLH < daylength_if))
            PF = (daylength_if - DLH) / (daylength_if - daylength_ins)
        end where
    end if
end subroutine

! From cropCoeff v4.
function adjust_kcb(kcb, hum_min, wind, height) result(kcb_adj)
    ! todo: why not daily correction?
    real(rk), intent(in) :: kcb(:)
    real(rk), intent(in) :: hum_min(:)
    real(rk), intent(in) :: wind(:)
    real(rk), intent(in) :: height(:)
    real(rk), allocatable :: kcb_adj(:)
    integer, allocatable :: r(:)
    real(rk) :: CF, diff
    integer :: i, s, e, n

    n = size(kcb)
    Allocate(kcb_adj(n), r(n))
    kcb_adj = kcb
    r = 0
    r = pack([(i, i=1, n)], kcb /= no_value, [(0, i=1, n)])

    do i =1, size(r) - 1
        s = r(i)
        e = r(i+1)

        if ((s == 0) .or. (e == 0)) exit

        if ((kcb(e) > 0.45) .and. (kcb(s) > 0.45)) then
            ! calculate difference and check phase
            diff = kcb(e) - kcb(s)
            if (diff <= 0.) then
                CF = calcKcbCorrFact(mean(hum_min(s:e)), mean(wind(s:e)), mean(height(s:e)))
                if (diff == 0.) kcb_adj(s) = kcb_adj(s)+CF ! adjust the first only for flat phase
                kcb_adj(e) = kcb_adj(e)+CF
            end if
        end if
    end do
end function

! From cropCoeff v4.
function calcKcbCorrFact(RHmin, Wind, hc) result(kcbCorrFact)
    real(rk) :: RHmin, Wind, hc
    real(rk) :: kcbCorrFact

    if (RHmin < 20) then
        RHmin = 20
    else    if (RHmin > 80) then
        RHmin = 80
    end if

    if (Wind < 1) then
        Wind = 1
    else if (Wind > 6) then 
        Wind = 6
    end if

    if (hc < 0.1) then
        hc = 0.1
    else if (hc > 10) then
        hc = 10
    end if

    kcbCorrFact = (0.04_rk * (Wind - 2._rk) - 0.004_rk * (RHmin - 45._rk)) * (hc / 3._rk) ** 0.3_rk
end function

end module mod_cropcoeff