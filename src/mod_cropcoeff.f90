!todo: eventually rename (mod_build_crop_ts?)
module mod_cropcoeff
use mod_utility, only: rk, pi, no_value, add_padding
use mod_initialization, only: options, cell_info, weather_time_series, crop_db, crop_time_series
use mod_spacetime, only: date, add_days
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

    real :: temp_max(:), temp_min(:), hum_min(:), wind(:)
    integer :: window = 10
    type(date) :: start_date

    start_date = add_days(start_date, - window)

    do i=1, options%tot_cells

        ! extends weather time series (needed for moving means)
        call add_padding(weather%temp_max(:,i), temp_max, window)
        call add_padding(weather%temp_min(:,i), temp_min, window)
        call add_padding(weather%hum_min(:,i),  hum_min,  window)
        call add_padding(weather%wind(:,i),     wind,     window)

        call computeCropSeq_v4(cell(i)%latitude, start_date, temp_max, temp_min, hum_min, wind, &
                              & mov_mean_width, crop_seq(cell(i)%landuse_id)%crop_list, )
    end do
end subroutine

! This subroutine is taken from CropCoeff v4.
subroutine computeCropSeq_v4(latitude, startDay, temp_max, temp_min, hum_min, wind, &
                            & mov_mean_width, crop_list, DoY, cropsOverYear, T_GDD_corr, &
                            & cropInField, lai, hc, kcb, adjKcb, sr, ky, cn, fc, &
                            & r_stress, printFun)
    Real(rk), intent(in) :: latitude
    type(date), intent(in) :: startDay
    Real(rk), intent(in), dimension(:) :: temp_max, temp_min, hum_min, wind
    integer, intent(in) :: mov_mean_width
    type(Crop), Intent(in), dimension(:) :: crop_list
    
    integer, intent(out), dimension(:), allocatable :: DoY,cropsOverYear,cropInField
    real(rk), intent(out), dimension(:), allocatable :: T_GDD_corr, lai, hc,kcb,adjKcb, sr, ky, cn, fc, r_stress
            
    integer :: nOfDays, i,  c, s, e, timeSpan, harvestGDDIdx
    integer, dimension(:), allocatable :: sowIndex, maxHarvestIndex
    real(rk) :: minPF, minVF, maxGDD
    real(rk), dimension(:), allocatable :: Tave, DLH,Tmax_sub,Tmin_sub,Tave_sub,DLH_sub
    real(rk), dimension(:), allocatable :: T_GDD_sub,GDD_cum_sub, T_GDD_corr_sub,VF_sub, PF_sub
    integer, dimension(:), allocatable ::  rows
    
    real(rk), dimension(:), allocatable :: parGDD, parKcb, parLAI, parHc, parSr, parKy, parCNvalue, parFc, par_r_stress
    
    interface
        subroutine printFun(text)
            character(len=*):: text
        end subroutine
    end interface


    nOfDays = size(temp_max, DIM=1)
    call calculateDoY(startDay,nOfDays,DoY)

    ! make a list of crops in field
    allocate(cropsOverYear(nOfDays),T_GDD_corr(nOfDays), cropInField(nOfDays))
    allocate(lai(nOfDays), hc(nOfDays),kcb(nOfDays),adjKcb(nOfDays), sr(nOfDays), ky(nOfDays), cn(nOfDays), fc(nOfDays))
    allocate(r_stress(nOfDays))
    cropInField = 0. ! FIX 1.
    cropsOverYear = 0 ! crops always has id from 1
    T_GDD_corr = 0.
    lai = no_value
    hc = no_value
    kcb = no_value
    adjKcb = no_value 
    sr = no_value
    ky = no_value
    cn = no_value
    fc = no_value
    
    r_stress = no_value

    !print*, 'min lai after allocation: ', minval(lai)
            
    
    Tave = 0.5*(temp_max+temp_min)
    
    ! make movable mean
    Tave = movMean(Tave, mov_mean_width)
    
    ! calculate daylength
    call calculateDLH(DoY, latitude, DLH)
    
    ! for each crop in cropsequence
    do c=1, size(crop_list)
        !CALL printFun('Processing crop '//trim(cropList(c)%cropName))
            
        ! make the params with multiple harvest
        parGDD = repeatPars(crop_list(c)%GDD, crop_list(c)%HarvNum_max, .true.)
        parKcb = repeatPars(crop_list(c)%Kcb, crop_list(c)%HarvNum_max, .false.)
        parLAI = repeatPars(crop_list(c)%LAI, crop_list(c)%HarvNum_max, .false.)
        parHc = repeatPars(crop_list(c)%Hc, crop_list(c)%HarvNum_max, .false.)
        parSr = repeatPars(crop_list(c)%Sr, crop_list(c)%HarvNum_max, .false.)
        parKy = repeatPars(crop_list(c)%Ky, crop_list(c)%HarvNum_max, .false.)
        parCNvalue = repeatPars(crop_list(c)%CNvalue, crop_list(c)%HarvNum_max, .false.)
        parFc = repeatPars(crop_list(c)%fc, crop_list(c)%HarvNum_max, .false.)
        
        par_r_stress = repeatPars(crop_list(c)%r_stress, crop_list(c)%HarvNum_max, .false.)
        
        
        maxGDD = maxval(parGDD)
        
        ! select the period for sowing
        sowIndex = findSowingDate_v4(Tave,DoY,&
                                                        crop_list(c)%SowingDate_min, &
                                                        crop_list(c)%SowingDelay_max,&
                                                        crop_list(c)%Tsowing,&
                                                        crop_list(c)%Vern)
        ! select period for harvesting
        maxHarvestIndex = findharvestDate_v4(DoY,&
                                            crop_list(c)%HarvestDate_max, &
                                            sowIndex)
        
        do i=1,size(sowIndex)
            ! "sow" and assign crop id
            s = sowIndex(i)
            e = maxHarvestIndex(i)
            
            if ((s == 0) .or. (e == 0)) then
                exit
            end if
            
            
            if (e>nOfDays) then
                call printFun('MaxHarvestIndex greater than maximum number of days')
                e=nOfDays
            end if 
            ! TODO: check when s<e
            
            if (s>e) exit
            
            !CALL printFun('Crop sowed at '//trim(intToStr(s)))
            !CALL printFun('Crop harvest at '//trim(intToStr(e)))
            
            timeSpan = e-s+1
            !print*,'timeSpan = ', timeSpan
            
            ! set crop
            !print*,'s = ', s, ' e = ', e
            cropsOverYear(s:e) = crop_list(c)%cropId
            cropInField(s:e) = 1
            
            ! mark previous day to make field free
            if (crop_list(c)%CropsOverlap>0) then
                cropInField(s-crop_list(c)%CropsOverlap:s-1) = 0
            end if
            
            ! check if there is enough time from the previous crop
            if ((crop_list(c)%CropsOverlap>0).and.(crop_list(c)%CropsOverlap<s)) then
                ! check id s is one
                cropsOverYear(s-crop_list(c)%CropsOverlap:s-1) = 0.
            end if
            
            ! make a subset of variable
            if (ALLOCATED(Tmax_sub) .eqv. .true.) then
                ! clear arrays
                deallocate(Tmax_sub,Tmin_sub,Tave_sub,DLH_sub, PF_sub,VF_sub)
            end if 
            
            allocate(Tmax_sub(timeSpan),Tmin_sub(timeSpan),Tave_sub(timeSpan),DLH_sub(timeSpan),&
                            VF_sub(timeSpan),PF_sub(timeSpan))

            Tmax_sub = temp_max(s:e)
            Tmin_sub = temp_min(s:e)
            Tave_sub = Tave(s:e)
            DLH_sub = DLH(s:e)
            
            VF_sub = 1.
            PF_sub =1
            
            call calculateGDD(Tmax_sub, Tmin_sub, &
                                        crop_list(c)%Tdaybase, crop_list(c)%Tcutoff, &
                                        T_GDD_sub)
            
            !CALL printFun('Max GDD '//trim(realToStr(maxval(T_GDD_sub))))
        
            if (crop_list(c)%Vern .eqv. .true.) then
                CALL vernalization(Tave_sub, crop_list(c)%Tv_min, crop_list(c)%Tv_max,&
                                            crop_list(c)%Vslope, crop_list(c)%Vstart, &
                                            crop_list(c)%Vend, crop_list(c)%VFmin, &
                                            VF_sub)
            end if
            !print*, 'len(VF_sub) after', size(VF_sub)
        

            if (crop_list(c)%ph_r >0) then
                CALL photoperiod(DLH_sub, &
                                            crop_list(c)%ph_r, crop_list(c)%daylength_if, crop_list(c)%daylength_ins,&
                                            PF_sub)
            end if
        
            !print*, 'len(PF_sub after)', size(PF_sub)
            
            ! Computes GDD considering both VF and PF
            T_GDD_corr_sub = T_GDD_sub * min(VF_sub, PF_sub)
            !CALL printFun('Max GDD after VF, PF '//trim(realToStr(maxval(T_GDD_corr_sub))))
            
            GDD_cum_sub = cumsum(T_GDD_corr_sub)  ! PhD Thesis Anna Borghi: eq i-85 page 173
            
            !CALL printFun('Max cum GDD '//trim(realToStr(maxval(GDD_cum_sub))))
            
            ! limit cumulative GDD to the maximum just before harvesting
            where (GDD_cum_sub>maxGDD)
                GDD_cum_sub =maxGDD
            end where
            
            rows =  findloc(GDD_cum_sub, maxGDD)
            if (size(rows)>0) then
                harvestGDDIdx = rows(1)
                if (harvestGDDIdx>0) GDD_cum_sub(harvestGDDIdx+1:) = 0. ! after harvest (maxGDD obtained), set GDD to zero
            end if
                            
            !CALL printFun('Max cum GDD after harvest '//trim(realToStr(maxval(GDD_cum_sub))))
                            
            T_GDD_corr(s:e)=GDD_cum_sub
            
            ! assign pars lai, hc,kcb, sr, cn
            ! TODO: ADD KY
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
            
            !call printFun('*** Assign Adjusted Kcb ***')
            if (crop_list(c)%adj_flag .eqv. .true.) then
                adjKcb(s:e) = adjustKcb(kcb(s:e),hum_min(s:e), wind(s:e), hc(s:e))
            else
                adjKcb(s:e) = kcb(s:e)
            end if
            
            kcb(s:e) = fillMissingL(kcb(s:e))
            adjKcb(s:e) = fillMissingL(adjKcb(s:e))
            hc(s:e) = fillMissingL(hc(s:e))
            
            if ((s-1)>0) kcb(s-1) = minval(parKcb)
            if ((e+1)<nOfDays) kcb(e+1) = minval(parKcb)
            if ((s-1)>0) adjKcb(s-1) = minval(parKcb)
            if ((e+1)<nOfDays) adjKcb(e+1) = minval(parKcb)
            
            
            !call printFun('*** Assign Sr ***')
            sr(s:e) = computeParamsDistro_v4(GDD_cum_sub, parGDD, parSr,printFun)
            sr(s:e) = fillMissingL(sr(s:e))
            if ((s-1)>0) sr(s-1) = minval(parSr)
            if ((e+1)<nOfDays) sr(e+1) = minval(parSr)
            
            !call printFun('*** Assign Ky ***')
            ky(s:e) = computeParamsDistro_v4(GDD_cum_sub, parGDD, parKy,printFun)
            ky(s:e) = fillMissingL(ky(s:e))
            if ((s-1)>0) ky(s-1) = minval(parKy)
            if ((e+1)<nOfDays) ky(e+1) = minval(parKy)
            
            !call printFun('*** Assign CN ***')
            cn(s:e) = computeParamsDistro_v4(GDD_cum_sub, parGDD, parCNvalue,printFun)
            cn(s:e) = fillMissingK(cn(s:e))
            if ((s-1)>0) cn(s-1) = minval(parCNvalue)
            if ((e+1)<nOfDays) cn(e+1) = minval(parCNvalue)

            !call printFun('*** Assign fc ***')
            fc(s:e) = computeParamsDistro_v4(GDD_cum_sub, parGDD, parFc,printFun)
            fc(s:e) = fillMissingL(fc(s:e))
            if ((s-1)>0) fc(s-1) = minval(parFc)
            if ((e+1)<nOfDays) fc(e+1) = minval(parFc)
            
            !call printFun('*** Assign r_stress ***')
            r_stress(s:e) = computeParamsDistro_v4(GDD_cum_sub, parGDD, par_r_stress,printFun)
            r_stress(s:e) = fillMissingL(r_stress(s:e))
            if ((s-1)>0) r_stress(s-1) = minval(par_r_stress)
            if ((e+1)<nOfDays) r_stress(e+1) = minval(par_r_stress)

        end do
        
        !call printFun('### end crop ###')
    end do

end subroutine
! 
