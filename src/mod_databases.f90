!todo: implement!

! This module will hold 1)types, 2)global variables and 3)file-reading procedures
! that are related to databases (soil_db, crop_db, irr_db).
! Procedures will be as close as possible to original ones (cropcoeff v4, idragra v2),
! , to allow for parallel testing with v2.

     ! read_crop parameters file 
subroutine read_crop_par(parFilePath, aCrop, errorFlag, debug)
    ! This subroutine reads from the file "cropname.tab" info to inizialize
    ! an element of the array "crops"
    ! INOUT: aCrop -> An element of type <crop>. Info read are put here
    ! OUT: ErrorFlag -> 0 if no error occours
    ! IN: Debug -> Useful to print debug info
    implicit none
    CHARACTER(len=*) :: parFilePath
    type(Crop), intent(inout) :: aCrop
    integer, intent(out) :: errorFlag
    logical, optional, intent(in) :: debug

    integer :: i, free_unit, ios, ie, checkstat ! To iter anc  check for errors
    character(LEN=max_str_len) :: rubbish ! To read and (eventually) throw away char
    character(len=max_str_len) :: buffer, label
    integer :: ncols
    integer :: line
    integer :: p
    
    integer, dimension(:), allocatable :: maxIdx
    
    ncols = -1
    line = 0
    errorFlag = 0

    call seek_un( ErrorFlag, free_unit) !Look for a free unit
    open ( unit = free_unit, file = trim(parFilePath), &
            & status = 'old', action="read", iostat = ios )
    if( ios /= 0 ) then ! Check for reading errors
        errorFlag = 1
        call print_message(errorFlag,"mod_io_file","read_crop_par","Error opening file",&
                & parFilePath)
    end if
    
    p = scan(parFilePath, '/',.true.)
    aCrop%cropName = parFilePath(p+1:)
    p = scan(aCrop%cropName, '.',.true.)
    aCrop%cropName = aCrop%cropName(1:p-1)
    aCrop%fileName = parFilePath
    
    allocate(aCrop%GDD(max_str_len), aCrop%Kcb(max_str_len), aCrop%LAI(max_str_len), aCrop%Hc(max_str_len), &
                    aCrop%Sr(max_str_len),aCrop%Ky(max_str_len), aCrop%CNvalue(max_str_len), aCrop%fc(max_str_len),&
                    aCrop%r_stress(max_str_len))
                    
    ! init variable
    aCrop%r_stress = nodatar
    
    do while (ios == 0)
        read (free_unit, '(A)', iostat=ios) buffer
        if (ios == 0) then
            line = line + 1
            call replace_char(buffer, achar(9),' ')
            buffer = remove_rep_char(buffer,' ')
            CALL split_string(buffer,  '#', buffer, rubbish)
            CALL split_string(buffer,  '=', label, buffer)
            call lower_case(label)
            
            label = trim(label) ! clear whitespaces
            buffer = trim(buffer) ! clear whitespaces
            ! check ent of table
            if  (label =='endtable') then
                ! stop reading table
                !print *,'stop table'
                ncols=-1
            end if

            !print *,'after edit: ',buffer
            
            if (ncols==-1) then
                !print *,trim(label), ' len: ',len(label),' len_trim: ',len_trim(label)
                select case (label)
                    case('sowingdate_min')
                        aCrop%SowingDate_min = string_to_int(buffer)
                    case('sowingdelay_max')
                        aCrop%SowingDelay_max = string_to_int(buffer)
                    case('harvestdate_max')
                        aCrop%HarvestDate_max = string_to_int(buffer)
                    case('harvnum_max')
                        aCrop%HarvNum_max = string_to_int(buffer)
                    case('cropsoverlap')
                        aCrop%CropsOverlap = string_to_int(buffer)
                    case('tsowing')
                        aCrop%Tsowing = string_to_real(buffer)
                    case('tdaybase')
                        aCrop%Tdaybase = string_to_real(buffer)
                    case('tcutoff')
                        aCrop%Tcutoff = string_to_real(buffer)
                    case('vern')
                        aCrop%Vern = string_to_bool(buffer)
                    case('tv_min')
                        aCrop%Tv_min = string_to_real(buffer)
                    case('tv_max')
                        aCrop%Tv_max = string_to_real(buffer)
                    case('vfmin')
                        aCrop%VFmin = string_to_real(buffer)
                    case('vstart')
                        aCrop%Vstart = string_to_int(buffer)
                    case('vend')
                        aCrop%Vend = string_to_int(buffer)
                    case('vslope')
                        aCrop%Vslope = string_to_real(buffer)
                    case('ph_r')
                        aCrop%ph_r = string_to_int(buffer)
                    case('daylength_if')
                        aCrop%daylength_if = string_to_int(buffer)
                    case('daylength_ins')
                        aCrop%daylength_ins = string_to_int(buffer)
                    case('wp')
                        aCrop%WP = string_to_real(buffer)
                    case('fsink')
                        aCrop%fsink = string_to_real(buffer)
                    case('tcrit_hs')
                        aCrop%Tcrit_HS = string_to_real(buffer)
                    case('tlim_hs')
                        aCrop%Tlim_HS = string_to_real(buffer)
                    case('hi')
                        aCrop%HI = string_to_real(buffer)
                    case('kyt')
                        aCrop%kyT = string_to_real(buffer)
                    case('ky1')
                        aCrop%ky1 = string_to_real(buffer)
                    case('ky2')
                        aCrop%ky2 = string_to_real(buffer)
                    case('ky3')
                        aCrop%ky3 = string_to_real(buffer)
                    case('ky4')
                        aCrop%ky4 = string_to_real(buffer)
                    case('praw')
                        buffer = trim(replace_string(buffer,'*',trim(realToStr(nodatar))))
                        read(buffer,*,iostat=ie) aCrop%pRaw
                    case('ainterception')
                        aCrop%aInterception = string_to_real(buffer)
                    case('cl_cn')
                        aCrop%cl_CN = string_to_int(buffer)
                    case('irrigation')
                        aCrop%Irrigation = string_to_bool(buffer)
                    case('adj_flag')
                        aCrop%adj_flag = string_to_bool(buffer)
                    !case('ke') ![obsolete]
                    !    aCrop%Ke = string_to_real(buffer)
                    !case('kt') ![obsolete]
                    !    aCrop%Kt = string_to_real(buffer)
                    case('rft')
                        aCrop%RFt = string_to_real(buffer)
                    case('gdd kcb lai hc sr')
                        ! start reading 5xcols table
                        !print *,'init table 5'
                        ncols = 5
                        i=1
                    case('gdd kcb lai hc sr cn')
                        ! start reading 6xcols table
                        !print *,'init table 6'
                        ncols = 6
                        i=1
                    case('gdd kcb lai hc sr cn fc')
                        ! start reading 7xcols table
                        !print *,'init table 7'
                        ncols = 7
                        i=1
                    case('gdd kcb lai hc sr cn fc r_stress')
                        ! start reading 8xcols table
                        !print *,'init table 8'
                        ncols = 8
                        i=1
                    case('gdd kcb lai hc sr cn fc r_stress ky')
                        ! start reading 9xcols table
                        ncols = 9
                        i=1
                    CASE('endtable')
                        i=i-1 ! update row counter
                        ncols = -1
                    CASE('')
                        write (buffer, "(I2)") line
                    CASE DEFAULT
                        CALL print_message(2,"mod_io_file","read_crop_par","Unrecognized variable:",label)
                end select
            elseif (ncols == 5) then
                !print *,'read row 5',trim(label)
                buffer = trim(replace_string(label,'*',trim(realToStr(nodatar))))
                read(buffer,*,iostat=ie) aCrop%GDD(i), aCrop%Kcb(i), aCrop%LAI(i), aCrop%Hc(i), aCrop%Sr(i)
                aCrop%CNvalue(i) = nodatar
                aCrop%fc(i) = nodatar
                aCrop%r_stress(i) = 0.0D0
                aCrop%Ky(i) = nodatar
                i=i+1
            ELSEif (ncols == 6) then
                !print *,'read row 6'
                buffer = trim(replace_string(label,'*',trim(realToStr(nodatar))))
                read(buffer,*) aCrop%GDD(i), aCrop%Kcb(i), aCrop%LAI(i), aCrop%Hc(i), aCrop%Sr(i),aCrop%CNvalue(i)
                aCrop%fc(i) = nodatar
                aCrop%r_stress(i) = 0.0D0
                aCrop%Ky(i) = nodatar
                i=i+1
            ELSEif (ncols == 7) then
                !print *,'read row 7'
                buffer = trim(replace_string(label,'*',trim(realToStr(nodatar))))
                read(buffer,*) aCrop%GDD(i), aCrop%Kcb(i), aCrop%LAI(i), aCrop%Hc(i), aCrop%Sr(i),aCrop%CNvalue(i),aCrop%fc(i)
                aCrop%r_stress(i) = 0.0D0
                aCrop%Ky(i) = nodatar
                i=i+1
            ELSEif (ncols == 8) then
                !print *,'read row 8'
                buffer = trim(replace_string(label,'*',trim(realToStr(nodatar))))
                read(buffer,*) aCrop%GDD(i), aCrop%Kcb(i), aCrop%LAI(i), aCrop%Hc(i), aCrop%Sr(i),&
                                        aCrop%CNvalue(i),&
                                        aCrop%fc(i),&
                                        aCrop%r_stress(i)
                aCrop%Ky(i) = nodatar
                i=i+1
            ELSEif (ncols == 9) then
                    !print *,'read row 8'
                    buffer = trim(replace_string(label,'*',trim(realToStr(nodatar))))
                    read(buffer,*) aCrop%GDD(i), aCrop%Kcb(i), aCrop%LAI(i), aCrop%Hc(i), aCrop%Sr(i),&
                                            aCrop%CNvalue(i),&
                                            aCrop%fc(i),&
                                            aCrop%r_stress(i),&
                                            aCrop%Ky(i)
                    i=i+1 
            end if
        end if
    end do
    
    close(free_unit)
            
    ! resize parameters array
    call resize_array(aCrop%GDD,i)
    call resize_array(aCrop%Kcb,i)
    call resize_array(aCrop%LAI,i)
    call resize_array(aCrop%Hc,i)
    call resize_array(aCrop%Sr,i)
    call resize_array(aCrop%Ky,i)
    call resize_array(aCrop%CNvalue,i)
    call resize_array(aCrop%fc,i)
    
    CALL resize_array(aCrop%r_stress,i)
    
    ! replace nodata with interpolated values
    aCrop%Kcb = fillMissingL(aCrop%Kcb, aCrop%GDD)
    aCrop%LAI = fillMissingL(aCrop%LAI, aCrop%GDD)
    aCrop%Hc = fillMissingL(aCrop%Hc, aCrop%GDD)
    aCrop%Sr = fillMissingL(aCrop%Sr, aCrop%GDD)
    aCrop%Ky = fillMissingL(aCrop%Ky, aCrop%GDD)
    aCrop%fc = fillMissingL(aCrop%fc, aCrop%GDD)
    
    aCrop%r_stress = fillMissingL(aCrop%r_stress) ! use linear because plant stress resistance can gradually change according to the maturity
    
    ! adjust CN
    do i=1, size(aCrop%Kcb)
        if (aCrop%CNvalue(i) == nodatar) then
            aCrop%CNvalue(i) = 1.
            if (aCrop%Kcb(i) == 0.) aCrop%CNvalue(i) = 0.
            if (aCrop%Kcb(i) >= 0.45) aCrop%CNvalue(i) = 2.
        end if
    end do
    
    ! TODO: check if this method is correct
    aCrop%Ky(1) = aCrop%ky1 ! start phase
    aCrop%Ky(size(aCrop%Ky)) = aCrop%ky4  ! ending phase
    do i=1, size(aCrop%Kcb)
        if (aCrop%Ky(i) == nodatar) then
            if (aCrop%Kcb(i) < 0.45) aCrop%Ky(i) = aCrop%ky2 ! in the low-middle development
            if (aCrop%Kcb(i) >= 0.45) aCrop%Ky(i) = aCrop%ky3 ! in the high-middle development
        end if
    end do
    
    ! DON'T adjust cf: negative value says to idragra to calculate it according to the formula
            
end subroutine read_crop_par
