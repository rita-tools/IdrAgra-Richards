!todo: eventually rename (mod_build_crop_ts?)
module mod_cropcoeff
use mod_utility, only: rk, pi, no_value, add_padding, get_moving_mean, cumsum
use mod_initialization, only: options, cell_info, weather_time_series, crop_db, crop_time_series, crop_properties_database
use mod_spacetime, only: date, add_days, get_daylight_hrs, is_leap
implicit none
private
public :: launch_cropcoeff


! This module is made of several functions/subroutines that are called during initialization:

! 1- Uses weather to determine crop sowing+harvest dates
!    (after reading land uses to know which crop goes where)

! 2- Calculates gdd accumulation

! 3- Uses GDD to write crop time series (populates crop_ts%kcb, crop_ts%lai, ...)
!    (after reading crop parameters)

contains

subroutine launch_cropcoeff (weather, cell, crop_ts, start_date)
    type(cell_info), intent(in) :: cell
    type(weather_time_series), intent(in) :: weather  ! weather%variable(dos, cell)
    type(crop_time_series), intent(out) :: crop_ts

    real, allocatable :: temp_max(:), temp_min(:), hum_min(:), wind(:)
    real, allocatable :: gdd(:), id(:), lai(:), hc(:), kcb(:), adjKcb(:), sr(:), ky(:), cn(:), fc(:), r_stress(:)
    logical, allocatable :: is_growing(:)
    integer :: window = 10
    type(date) :: start_date
    type(crop_properties_database), allocatable :: crop_par(:)



    start_date = add_days(start_date, - window)

    do i=1, options%tot_cells

        ! extends weather time series (needed for moving means)
        temp_max = add_padding(weather%temp_max(:,i), window)
        temp_min = add_padding(weather%temp_min(:,i), window)
        hum_min  = add_padding(weather%hum_min(:,i),  window)
        wind     = add_padding(weather%wind(:,i),     window)

        ! This way of passing crop parameters is not ideal/consistent with the rest of the code,
        ! but allowed to keep computeCropSeq_v4 (almost) unchanged from CropCoeff v4.
        allocate (crop_par(landuse_db(cell%landuse_id)%crop_ids))
        do i = 1, size(crop_par)
            crop_par(i) = crop_db(i)
        end do

        call computeCropSeq_v4(cell(i)%latitude, start_date, temp_max, temp_min, hum_min, wind, mov_mean_width, crop_par &!<-- input
                              & , gdd, id, is_growing, lai, hc, kcb, adjKcb, sr, ky, cn, fc, r_stress                    &!<-- output
                              & , printfun)

        ! filling missing values - todo: is this already done in computeCropSeq_v4?

        ! Makes sure all data is 0 when crop is not growing - todo: check if this is needed
        gdd = gdd *       merge(1.0, 0.0, is_growing)
        lai = lai *       merge(1.0, 0.0, is_growing)
        hc = hc *         merge(1.0, 0.0, is_growing)
        kcb = kcb *       merge(1.0, 0.0, is_growing)
        adjKcb = adjKcb * merge(1.0, 0.0, is_growing)
        sr = sr *         merge(1.0, 0.0, is_growing)
        ky = ky *         merge(1.0, 0.0, is_growing)
        cn = cn *         merge(1.0, 0.0, is_growing)
        fc = fc *         merge(1.0, 0.0, is_growing)
        r_stress=r_stress*merge(1.0, 0.0, is_growing)

        ! These are currently used in the code
        crop_ts%id(:,i) = id(1+window:options%sim_length+window)
        crop_ts%lai(:,i) = lai(1+window:options%sim_length+window)
        crop_ts%kcb(:,i) = kcb(1+window:options%sim_length+window) ! or is adjKcb used instead?
        crop_ts%root_z(:,i) = sr(1+window:options%sim_length+window)
        crop_ts%cn_input_pheno(:,i) = cn(1+window:options%sim_length+window)
        crop_ts%height(:,i) = hc(1+window:options%sim_length+window)

        ! these are not used in the code (yet)
        !crop_ts%adjKcb(:,i) = adjKcb(1+window:options%sim_length+window)
        !crop_ts%ky(:,i) = ky(1+window:options%sim_length+window)
        !crop_ts%fc(:,i) = fc(1+window:options%sim_length+window)
        !crop_ts%r_stress(:,i) = r_stress(1+window:options%sim_length+window)
        !crop_ts%doy(:,i) = doy(1+window:options%sim_length+window)
        !crop_ts%is_growing(:,i) = is_growing(1+window:options%sim_length+window)
        !crop_ts%gdd(:,i) = gdd(1+window:options%sim_length+window)
        deallocate(crop_par)
    end do
end subroutine ! --> back to mod_initialization!

! This subroutine is taken from CropCoeff v4.
subroutine computeCropSeq_v4(latitude, start_date, temp_max, temp_min, hum_min, wind, mov_mean_width, crop_par,      &!<-- input
                            & cropsOverYear, T_GDD_corr, is_growing, lai, hc, kcb, adjKcb, sr, ky, cn, fc, r_stress, &!<-- output
                            & printFun)
    real(rk), intent(in) :: latitude
    type(date), intent(in) :: start_date
    real(rk), intent(in), dimension(:) :: temp_max, temp_min, hum_min, wind
    integer, intent(in) :: mov_mean_width
    type(crop_properties_database), intent(in), dimension(:) :: crop_par
    integer, intent(out), dimension(:), allocatable :: cropsOverYear
    logical, intent(out), dimension(:), allocatable:: is_growing
    real(rk), intent(out), dimension(:), allocatable :: T_GDD_corr, lai, hc,kcb,adjKcb, sr, ky, cn, fc, r_stress

    integer :: nOfDays, i, c, s, e, timeSpan, harvestGDDIdx
    integer, dimension(:), allocatable :: sow_dates, harvest_dates, DoY, rows
    real(rk) :: minPF, minVF, maxGDD
    real(rk), dimension(:), allocatable :: Tave, dlh,Tmax_sub,Tmin_sub,Tave_sub,DLH_sub
    real(rk), dimension(:), allocatable :: T_GDD_sub,GDD_cum_sub, T_GDD_corr_sub,VF_sub, PF_sub
    real(rk), dimension(:), allocatable :: parGDD, parKcb, parLAI, parHc, parSr, parKy, parCNvalue, parFc, par_r_stress
    interface
        subroutine printFun(text)
            character(len=*) :: text
        end subroutine
    end interface
    
    nOfDays = size(temp_max)
    call calculateDoY(start_date,nOfDays,DoY) ! todo: isn't doy already part of the "date" type? In that case, I already calculated it during initialization. consider passing it as an argument

    ! make a list of crops in field
    allocate(cropsOverYear(nOfDays),T_GDD_corr(nOfDays), is_growing(nOfDays))
    allocate(lai(nOfDays), hc(nOfDays),kcb(nOfDays),adjKcb(nOfDays), sr(nOfDays), ky(nOfDays), cn(nOfDays), fc(nOfDays))
    allocate(r_stress(nOfDays))
    is_growing = .false.
    cropsOverYear = 0 ! crops always has id from 1
    T_GDD_corr = 0.
    lai = no_value; hc = no_value; kcb = no_value; adjKcb = no_value; sr = no_value
    ky = no_value; cn = no_value; fc = no_value; r_stress = no_value

    Tave = 0.5*(temp_max+temp_min)

    ! make movable mean
    Tave = get_moving_mean(Tave, mov_mean_width)

    ! calculate daylength
    dlh = get_daylight_hrs(DoY, latitude)

    ! for each crop in cropsequence
    do c=1, size(crop_par)
        ! make the params with multiple harvest
        parGDD      = repeat_par(crop_par(c)%gdd_prog,    crop_par(c)%HarvNum_max, .true.)
        parKcb      = repeat_par(crop_par(c)%kcb_prog,    crop_par(c)%HarvNum_max, .false.)
        parLAI      = repeat_par(crop_par(c)%lai_prog,    crop_par(c)%HarvNum_max, .false.)
        parHc       = repeat_par(crop_par(c)%height_prog, crop_par(c)%HarvNum_max, .false.)
        parSr       = repeat_par(crop_par(c)%root_z_prog, crop_par(c)%HarvNum_max, .false.)
        parKy       = repeat_par(crop_par(c)%Ky,       crop_par(c)%HarvNum_max, .false.)
        parCNvalue  = repeat_par(crop_par(c)%CNvalue,  crop_par(c)%HarvNum_max, .false.) ! not currently used in v2
        parFc       = repeat_par(crop_par(c)%fc,       crop_par(c)%HarvNum_max, .false.) ! not currently used in v2
        par_r_stress= repeat_par(crop_par(c)%r_stress, crop_par(c)%HarvNum_max, .false.) ! not currently used in v2

        maxGDD = maxval(parGDD)

        ! select the period for sowing and harvesting
        sow_dates = find_sow_dates(Tave, DoY, crop_par(c)%sow_date_min, crop_par(c)%sow_delay_max, &
                                    & crop_par(c)%sow_temp, crop_par(c)%is_winter_crop)
        harvest_dates = find_harvest_dates(DoY, crop_par(c)%harv_date_max, sow_dates)

        do i=1,size(sow_dates)
            ! "sow" and assign crop id
            s = sow_dates(i)
            e = harvest_dates(i)

            if ((s == 0) .or. (e == 0)) then
                exit ! no crop found
            end if

            if (e>nOfDays) then
                call printFun('MaxHarvestIndex greater than maximum number of days')
                e=nOfDays
            end if
            ! TODO: check when s<e

            if (s>e) exit

            timeSpan = e-s+1

            ! set crop
            cropsOverYear(s:e) = crop_par(c)%cropId
            is_growing(s:e) = .true.

            ! mark previous day to make field free
            if (crop_par(c)%CropsOverlap>0) then
                is_growing(s-crop_par(c)%CropsOverlap:s-1) = .false.
            end if

            ! check if there is enough time from the previous crop
            if ((crop_par(c)%CropsOverlap>0).and.(crop_par(c)%CropsOverlap<s)) then
                ! check id s is one
                cropsOverYear(s-crop_par(c)%CropsOverlap:s-1) = 0.
            end if

            ! make a subset of variable
            if (ALLOCATED(Tmax_sub)) then
                ! clear arrays
                deallocate(Tmax_sub,Tmin_sub,Tave_sub,DLH_sub, PF_sub,VF_sub)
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
                                        crop_par(c)%Tdaybase, crop_par(c)%Tcutoff, &
                                        T_GDD_sub)

            ! Corrects GDD for vernalization and photoperiod
            if (crop_par(c)%is_winter_crop) then
                CALL vernalization(Tave_sub, crop_par(c)%Tv_min, crop_par(c)%Tv_max,&
                                            crop_par(c)%Vslope, crop_par(c)%Vstart, &
                                            crop_par(c)%Vend, crop_par(c)%VFmin, &
                                            VF_sub)
            end if
            if (crop_par(c)%ph_r > 0) then
                CALL photoperiod(DLH_sub, &
                                            crop_par(c)%ph_r, crop_par(c)%daylength_if, crop_par(c)%daylength_ins,&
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

            ! assign pars lai, hc,kcb, sr, cn
            !call printFun('*** Assign LAI ***')
            lai(s:e) = computeParamsDistro_v4(GDD_cum_sub, parGDD, parLAI,printFun)
            lai(s:e) = fillMissingL(lai(s:e))
            if ((s-1)>0) lai(s-1) = minval(parLAI)
            if ((e+1)<nOfDays) lai(e+1) = minval(parLAI)
            !print*, 'min lai after compute: ', minval(lai)

            !call printFun('*** Assign Hc ***')
            hc(s:e) = computeParamsDistro_v4(GDD_cum_sub, parGDD, parHc,printFun)

            if ((s-1)>0) hc(s-1) = minval(parHc)
            if ((e+1)<nOfDays) hc(e+1) = minval(parHc)

            !call printFun('*** Assign Kcb ***')
            kcb(s:e) = computeParamsDistro_v4(GDD_cum_sub, parGDD, parKcb,printFun)
            if (crop_par(c)%adj_flag) kcb(s:e) = adjust_kcb(kcb(s:e),hum_min(s:e), wind(s:e), hc(s:e)) !kcb adjustment!
            kcb(s:e) = fillMissingL(kcb(s:e))
            if ((s-1)>0) kcb(s-1) = minval(parKcb)
            if ((e+1)<nOfDays) kcb(e+1) = minval(parKcb)
            
            !call printFun('*** Assign Sr ***')
            sr(s:e) = computeParamsDistro_v4(GDD_cum_sub, parGDD, parSr, printFun)
            sr(s:e) = fillMissingL(sr(s:e))
            if ((s-1)>0) sr(s-1) = minval(parSr)
            if ((e+1)<nOfDays) sr(e+1) = minval(parSr)

            !call printFun('*** Assign Ky ***')
            ky(s:e) = computeParamsDistro_v4(GDD_cum_sub, parGDD, parKy, printFun)
            ky(s:e) = fillMissingL(ky(s:e))
            if ((s-1)>0) ky(s-1) = minval(parKy)
            if ((e+1)<nOfDays) ky(e+1) = minval(parKy)

            !call printFun('*** Assign CN ***')
            cn(s:e) = computeParamsDistro_v4(GDD_cum_sub, parGDD, parCNvalue, printFun)
            cn(s:e) = fillMissingK(cn(s:e))
            if ((s-1)>0) cn(s-1) = minval(parCNvalue)
            if ((e+1)<nOfDays) cn(e+1) = minval(parCNvalue)

            !call printFun('*** Assign fc ***')
            fc(s:e) = computeParamsDistro_v4(GDD_cum_sub, parGDD, parFc, printFun)
            fc(s:e) = fillMissingL(fc(s:e))
            if ((s-1)>0) fc(s-1) = minval(parFc)
            if ((e+1)<nOfDays) fc(e+1) = minval(parFc)

            !call printFun('*** Assign r_stress ***')
            r_stress(s:e) = computeParamsDistro_v4(GDD_cum_sub, parGDD, par_r_stress, printFun)
            r_stress(s:e) = fillMissingL(r_stress(s:e))
            if ((s-1)>0) r_stress(s-1) = minval(par_r_stress)
            if ((e+1)<nOfDays) r_stress(e+1) = minval(par_r_stress)
        end do
    end do
end subroutine

function computeParamsDistro_v4(T_GDD_corr, GDDList, pValueList, printFun) result(parValues)
    real(dp), dimension(:), intent(in) :: T_GDD_corr
    real(dp), dimension(:), intent(in) :: GDDList, pValueList
    real(dp), dimension(:), allocatable :: parValues
            
    interface ! todo: why is this here? Decide if want to keep; if so, move to mod_utility and integrate in the rest of the code
        subroutine printFun(text)
            character(len=*) :: text
        end subroutine
    end interface

    integer, dimension(:), allocatable :: gddTest, infPoints, idx
    real(dp) :: gdd, pValue, maxGDD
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
        idx = pack([(i,i=1,n)],infPoints == 1.0,[(0,i=1,n)])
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
        call printFun('Idx is zero')
        !print*,'Max GDD value: ',maxGDD
        !print*,'Max GDD value recalc: ',maxval(T_GDD_corr)
    end if
    
    maxGDDIdx = idx(1)
    !call printFun('Max GDD index: '//trim(intToStr(maxGDDIdx)))
    !call printFun('Value at max GDD: '//trim(realToStr(parValues(maxGDDIdx))))
    
    ! assign interpolated value to the last -1
    if (parValues(maxGDDIdx)==no_value) then
        parValues(maxGDDIdx) =getValue(GDDList,pValueList,maxGDD)
        !call printFun('Assigned interpolated value: '//trim(realToStr(parValues(maxGDDIdx))))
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

! From cropCoeff v4. Used to calculate the day of year (DoY) for each day of the simulation, starting from a given date.
SUBROUTINE calculateDoY(startDate,nOfDays, nOfDay)
    Type(date), Intent(IN) :: startDate
    integer, INTENT(IN) :: nOfDays
    integer, dimension(:), ALLOCATABLE :: nOfDay
    integer :: i, nOfFirstDay, year

    allocate(nOfDay(nOfDays))
    nOfFirstDay = dayRank(startDate, .false.)
    year = startDate%year

    do i=1, nOfDays
        nOfDay(i) = nOfFirstDay
        nOfFirstDay = nOfFirstDay+1
        if (((is_leap(year) .eqv. .true.) .and. (nOfFirstDay>366)) .or. ((is_leap(year) .eqv. .false.) .and. (nOfFirstDay>365))) then
            ! end of year, reset counter
            nOfFirstDay = 1
            year = year+1
        end if
    end do
end subroutine

! From cropCoeff v4.
function find_sow_dates(Tave,DoY,minSowingDate,sowingDelay,T_sowing,isWinterCrop) result(sowingDateIdx)
    REAL(rk), dimension(:), intent(in) :: Tave
    INTEGER, dimension(:), intent(in) :: DoY
    INTEGER, intent(in) :: minSowingDate,sowingDelay
    REAL(rk), intent(in) :: T_sowing
    Logical, intent(in) :: isWinterCrop
    integer :: sowingDate, s,e,i, j, n
    integer, dimension(:), allocatable :: testTemp, flag, rows, sowingDateIdx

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
    INTEGER, dimension(:), intent(in) :: DoY, sowIndex
    INTEGER, intent(in) :: maxHarvestDate
    INTEGER, dimension(:), allocatable :: rows, maxHarvestIndex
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
    real :: valToAdd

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
subroutine vernalization(Tave, Tv_min, Tv_max, Vslope, Vstart, Vend, VFmin,VF) ! todo: make this a function?
    real(rk), dimension(:), Intent(in) :: Tave
    real(rk) :: Tv_min, Tv_max, VFmin
    integer :: Vslope, Vstart, Vend
    real(rk), dimension(:), allocatable :: VDsum
    real(rk), dimension(size(Tave,dim=1)), Intent(OUT) :: VF
    real(rk), dimension(size(Tave,dim=1)) :: Veff

    Veff = 0.  ! vernalization contribution of the day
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
function adjust_kcb(Kcb,RHmin, Wind, hc) result(adjKcb)
    ! todo: why not daily correction?
    real(rk), intent(in) :: Kcb(:)
    real(rk), intent(in) :: RHmin(:)
    real(rk), intent(in) :: Wind(:)
    real(rk), intent(in) :: hc(:)
    real(rk), allocatable :: adjKcb(:)
    real(rk), allocatable :: r(:)
    real(rk) :: CF, d
    integer :: i, s, e, n

    n = size(Kcb)
    Allocate(adjKcb(n), r(n))
    adjKcb = Kcb
    r = 0
    r = pack([(i,i=1,n)],Kcb/=no_value,[(0,i=1,n)])

    do i =1, size(r)-1
        s = r(i)
        e = r(i+1)

        if ((s == 0) .or. (e == 0)) exit

        if ((Kcb(e)>0.45).and.(Kcb(s)>0.45)) then
            ! calculate difference and check phase
            d = Kcb(e)-Kcb(s)
            if (d<=0.) then
                CF = calcKcbCorrFact(mean(RHmin(s:e)), mean(Wind(s:e)), mean(hc(s:e)))
                if (d==0.) adjKcb(s) = adjKcb(s)+CF ! adjust the first only for flat phase
                adjKcb(e) = adjKcb(e)+CF
            end if
        end if
    end do
end function

! From cropCoeff v4.
function calcKcbCorrFact(RHmin, Wind, hc) result(kcbCorrFact)
    real(dp) :: RHmin, Wind, hc
    real(dp) :: kcbCorrFact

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

    kcbCorrFact = (0.04 * (Wind - 2) - 0.004 * (RHmin - 45)) * (hc / 3) ** 0.3
end function

pure function fillMissingK(y) result (r)
    real(dp), intent(in) :: y(:)
    real(dp) :: r(size(y))
    integer, allocatable :: idx(:)
    integer :: i, j, nElem, eIdx, sIdx
    integer :: n
    n = size(y)
    r = y

    ! fill nan with constant value
    idx = pack([(i,i=1,n)],y /= no_value,[(0,i=1,n)])
    do i=1,size(idx)-1
        sIdx =idx(i)
        if (sIdx == 0) then
            exit
        end if
        eIdx = idx(i+1)
        ! note that eIdx element will be overwritten the next cycle
        r(sIdx:eIdx-1) = y(sIdx)
        !r(sIdx:eIdx) = y(sIdx)
    end do
end function

pure function fillMissingL(y,x) result (r)
    real(dp), intent(in) :: y(:)
    real(dp), optional, intent(in) :: x(:)
    real(dp) :: r(size(y))
    integer, allocatable :: idx(:)
    real(dp), allocatable :: xi(:)
    real(dp) :: m,q
    integer :: i, j, nElem, eIdx, sIdx
    integer :: n
    n = size(y)
    r = y

    allocate(xi(n))
    if(present(x)) then
        xi = x(1:n)
    else
        xi=1.
        xi = cumsum(xi)
    end if

    ! fill nan with linear interpolation
    idx = pack([(i,i=1,n)],y /= no_value,[(0,i=1,n)])
    do i=1,size(idx)-1
        sIdx =idx(i)
        if (sIdx == 0) then
            exit
        end if
        eIdx = idx(i+1)
        if (eIdx == 0) then
            exit
        end if
        nElem = eIdx-sIdx
        if (xi(eIdx)/=xi(sIdx)) then
            m = (y(eIdx)-y(sIdx))/(xi(eIdx)-xi(sIdx))
        else
            m = 0.
        end if

        q = y(sIdx)-m*xi(sIdx)

        if (nElem > 1) then
            do j=1,nElem-1
                r(sIdx+j) = m*xi(sIdx+j)+q
            end do
        end if
    end do
end function