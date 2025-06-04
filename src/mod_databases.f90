! This module will hold 1)types, 2)global variables and 3)file-reading procedures
! that are related to databases (soil_db, crop_db, irr_db).
! Procedures will be as close as possible to original ones (cropcoeff v4, idragra v2),
! , to allow for parallel testing with v2.
! todo: implement!
module mod_databases
use mod_utility, only: no_value, rk
use mod_spacetime, only: date
implicit none
private
public :: soil_db, crop_db, irr_db, read_crop_par, crop_properties_database, import_databases

type soil_properties_database ! profiles should be indexed correctly so that they match the soil_status%id
                              ! example call: ksat = soil_db(cell%id)%ksat(layer_n)
    integer :: num_layers
    real(rk), allocatable :: thickness(:) ! thickness of the layer (mm)
    real(rk), allocatable :: k_sat(:)
    real(rk), allocatable :: t_sat(:)
    real(rk), allocatable :: t_fc(:)
    real(rk), allocatable :: t_wp(:)
    real(rk), allocatable :: t_res(:)
    integer :: cn_group ! A=1, B=2, C=3, D=4
end type
type(soil_properties_database), allocatable :: soil_db(:) !####### GLOBAL VARIABLE #######

type crop_properties_database
    integer :: cn_class                     ! 1 = bare soil, 2 = row crops, 3 = small grains, ...
    real(rk) :: p_raw
    real(rk) :: root_distrib                ! If 0, roots are distributed uniformly throughout the root depth. If > 0, upper layers have exponentially more roots. !todo: consider adding a second parameter, that reduces root density in the very top layer (e.g 50 mm)
    real(rk) :: lai_max
    real(rk) :: a_intercept
    real(rk) :: sow_date_min
    real(rk) :: sow_temp
    real(rk) :: sow_delay_max
    real(rk) :: harv_date_max
    logical :: is_winter_crop
    real(rk), allocatable :: gdd_prog(:)    ! GDD thresholds used to simulate lai, kcb, height and root depth progression.
    real(rk), allocatable :: lai_prog(:)    ! lai values (m/m) at each GDD threshold
    real(rk), allocatable :: kcb_prog(:)    ! kcb values at each GDD threshold
    real(rk), allocatable :: height_prog(:) ! height (m) at each GDD threshold
    real(rk), allocatable :: root_z_prog(:) ! root depth (m) at each GDD threshold
!    real(rk) :: wat_prod                   ! water productivity (kg/m3) - not yet implemented
!    real(rk) :: ky                         ! sensitivity of yield to water stress - not yet implemented
end type
type(crop_properties_database), allocatable :: crop_db(:) !####### GLOBAL VARIABLE #######


type irrigation_methods_database
    integer :: id                           ! 1=Surface, 2=Sprinkler, 3=Micro, 4=Flood
    logical :: above_canopy                 ! If .true., irrigation water can be intercepted by vegetation.
    real(rk) :: fw                          ! fraction of soil surface that is wet during irrigation
    real(rk), dimension(24) :: irr_hours    ! fraction of daily irrigation that is delivered each hour of the day
    real(rk) :: trigger                     ! fraction of RAW that needs to be depleted for irrigation to begin
    real(rk) :: eff                         ! estimated ratio between evapotranspirable water and irrigation amount. The lower it is, the more water the model will apply.
                                              ! e.g. to increase soil mositure by 50 mm, if eff=0.8, the model will apply 62.5 mm; actual losses are not affected by this value.
end type
type(irrigation_methods_database), allocatable :: irr_db(:) !####### GLOBAL VARIABLE #######

contains

! Generates the global variables soiL_db, crop_db and irr_db from input files
subroutine import_databases()

    ! Import soil database
    call import_soil_db(soil_db) ! todo: pass file name and path as arguments

    ! Import crop database
    call import_crop_db(crop_db)

    ! Import irrigation database
    call import_irr_db(irr_db)

end subroutine import_databases

! read_crop parameters file (from cropcoeffv4)
subroutine read_crop_par(parFilePath, aCrop, errorFlag, debug)
    ! This subroutine reads from the file "cropname.tab" info to initialize
    ! an element of the array "crops"
    ! INOUT: aCrop -> An element of type <crop>. Info read are put here
    ! OUT: ErrorFlag -> 0 if no error occurs
    ! IN: Debug -> Useful to print debug info
    CHARACTER(len=*), intent(in) :: parFilePath
    type(Crop), intent(inout) :: aCrop
    integer, intent(out) :: errorFlag
    logical, optional, intent(in) :: debug

    integer :: i, free_unit, ios, ie, checkstat ! To iter and check for errors
    character(LEN=max_str_len) :: rubbish ! To read and (eventually) throw away char
    character(len=max_str_len) :: buffer, label
    integer :: ncols
    integer :: line
    integer :: p
    integer, dimension(:), allocatable :: maxIdx

    ncols = -1
    line = 0
    errorFlag = 0

    open (file=trim(parFilePath), newunit=unit, status='old', action="read", iostat=ios)
    if (ios /= 0) then
        errorFlag = 1
        call print_message(errorFlag,"mod_io_file","read_crop_par","Error opening file",&
                & parFilePath)
    end if

    p = scan(parFilePath, '/',.true.)
    aCrop%cropName = parFilePath(p+1:)
    p = scan(aCrop%cropName, '.',.true.)
    aCrop%cropName = aCrop%cropName(1:p-1)
    aCrop%fileName = parFilePath

    allocate(aCrop%GDD(max_str_len), aCrop%Kcb(max_str_len), aCrop%LAI(max_str_len), aCrop%Hc(max_str_len),  &
            & aCrop%Sr(max_str_len),aCrop%Ky(max_str_len), aCrop%CNvalue(max_str_len), aCrop%fc(max_str_len),&
            & aCrop%r_stress(max_str_len))

    ! init variable
    aCrop%r_stress = no_value

    do while (ios == 0)
        read (unit, '(A)', iostat=ios) buffer
        if (ios == 0) then
            line = line + 1
            call replace_char(buffer, achar(9),' ')
            buffer = remove_rep_char(buffer,' ')
            CALL split_string(buffer,  '#', buffer, rubbish)
            CALL split_string(buffer,  '=', label, buffer)
            call lower_case(label)
            
            label = trim(label) ! clear whitespaces
            buffer = trim(buffer) ! clear whitespaces
            ! check end of table
            if  (label =='endtable') then
                ! stop reading table
                ncols=-1
            end if

            if (ncols==-1) then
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
                        buffer = trim(replace_string(buffer,'*',trim(realToStr(no_value))))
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
                buffer = trim(replace_string(label,'*',trim(realToStr(no_value))))
                read(buffer,*,iostat=ie) aCrop%GDD(i), aCrop%Kcb(i), aCrop%LAI(i), aCrop%Hc(i), aCrop%Sr(i)
                aCrop%CNvalue(i) = no_value
                aCrop%fc(i) = no_value
                aCrop%r_stress(i) = 0.0D0
                aCrop%Ky(i) = no_value
                i=i+1
            ELSEif (ncols == 6) then
                !print *,'read row 6'
                buffer = trim(replace_string(label,'*',trim(realToStr(no_value))))
                read(buffer,*) aCrop%GDD(i), aCrop%Kcb(i), aCrop%LAI(i), aCrop%Hc(i), aCrop%Sr(i),aCrop%CNvalue(i)
                aCrop%fc(i) = no_value
                aCrop%r_stress(i) = 0.0D0
                aCrop%Ky(i) = no_value
                i=i+1
            ELSEif (ncols == 7) then
                !print *,'read row 7'
                buffer = trim(replace_string(label,'*',trim(realToStr(no_value))))
                read(buffer,*) aCrop%GDD(i), aCrop%Kcb(i), aCrop%LAI(i), aCrop%Hc(i), aCrop%Sr(i),aCrop%CNvalue(i),aCrop%fc(i)
                aCrop%r_stress(i) = 0.0D0
                aCrop%Ky(i) = no_value
                i=i+1
            ELSEif (ncols == 8) then
                !print *,'read row 8'
                buffer = trim(replace_string(label,'*',trim(realToStr(no_value))))
                read(buffer,*) aCrop%GDD(i), aCrop%Kcb(i), aCrop%LAI(i), aCrop%Hc(i), aCrop%Sr(i),&
                                aCrop%CNvalue(i),&
                                aCrop%fc(i),&
                                aCrop%r_stress(i)
                aCrop%Ky(i) = no_value
                i=i+1
            ELSEif (ncols == 9) then
                !print *,'read row 8'
                buffer = trim(replace_string(label,'*',trim(realToStr(no_value))))
                read(buffer,*) aCrop%GDD(i), aCrop%Kcb(i), aCrop%LAI(i), aCrop%Hc(i), aCrop%Sr(i),&
                                        aCrop%CNvalue(i),&
                                        aCrop%fc(i),&
                                        aCrop%r_stress(i),&
                                        aCrop%Ky(i)
                i=i+1 
            end if
        end if
    end do

    close(unit)

    ! resize parameters array
    call resize_array(aCrop%GDD,i)
    call resize_array(aCrop%Kcb,i)
    call resize_array(aCrop%LAI,i)
    call resize_array(aCrop%Hc,i)
    call resize_array(aCrop%Sr,i)
    call resize_array(aCrop%Ky,i)
    call resize_array(aCrop%CNvalue,i)
    call resize_array(aCrop%fc,i)
    call resize_array(aCrop%r_stress,i)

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
        if (aCrop%CNvalue(i) == no_value) then
            aCrop%CNvalue(i) = 1.
            if (aCrop%Kcb(i) == 0.) aCrop%CNvalue(i) = 0.
            if (aCrop%Kcb(i) >= 0.45) aCrop%CNvalue(i) = 2.
        end if
    end do

    ! TODO: check if this method is correct
    aCrop%Ky(1) = aCrop%ky1 ! start phase
    aCrop%Ky(size(aCrop%Ky)) = aCrop%ky4  ! ending phase
    do i=1, size(aCrop%Kcb)
        if (aCrop%Ky(i) == no_value) then
            if (aCrop%Kcb(i) < 0.45) aCrop%Ky(i) = aCrop%ky2 ! in the low-middle development
            if (aCrop%Kcb(i) >= 0.45) aCrop%Ky(i) = aCrop%ky3 ! in the high-middle development
        end if
    end do

    ! DON'T adjust cf: negative value says to idragra to calculate it according to the formula

end subroutine read_crop_par

subroutine import_soil_db(db)
    type(soil_properties_database), allocatable, intent(out) :: db(:)
    integer :: unit, iostat, i, num_soils = 0
    integer, allocatable :: id_list(:), n_layers(:)
    integer :: soil_id, layer, soil
    real(rk) :: thickness, ksat, t_sat, t_fc, t_wp, t_res
    character(len=64) :: path = 'Input/Soil/'
    character(len=64) :: file_name = 'profiles_db.txt'
    character(len=128) :: full_path

    full_path = trim(path)//trim(file_name)
    open (newunit=unit, file=full_path, status="old", action="read", iostat=iostat)
    if (iostat /= 0) then
        print *, "Couldn't open file: ", file_name, " in folder ", path, ". Terminating..."
        stop
    end if

    ! First pass: counts instances and allocates memory
    read(unit, *)    ! Skip header
    allocate(id_list(options%max_profiles), n_layers(options%max_profiles))
    n_layers = 0
    do
        read(unit, *, iostat=iostat) soil_id, layer, thickness, ksat, t_sat, t_fc, t_wp, t_res
        if (iostat /= 0) exit
        soil = no_value
        do i = 1, num_soils
            if (id_list(i) == soil_id) then
                soil = i
                exit
            end if
        end do
        if (soil == no_value) then  ! New soil_id found
            num_soils = num_soils + 1
            id_list(num_soils) = soil_id
            n_layers(num_soils) = 1
        else
            n_layers(soil) = n_layers(soil) + 1
        end if
    end do
    allocate(db(num_soils))
    do i = 1, num_soils
        db(i)%num_layers = n_layers(i)
        allocate(db(i)%thickness(n_layers(i)))
        allocate(db(i)%k_sat(n_layers(i)))
        allocate(db(i)%t_sat(n_layers(i)))
        allocate(db(i)%t_fc(n_layers(i)))
        allocate(db(i)%t_wp(n_layers(i)))
        allocate(db(i)%t_res(n_layers(i)))
    end do

    rewind(unit)  ! Second pass: stores data
    read(unit, *)  ! Skip header
    do
        read(unit, *, iostat=iostat) soil_id, layer, thickness, ksat, t_sat, t_fc, t_wp, t_res
        if (iostat /= 0) exit
        
        ! Find corresponding soil index (matching order in `id_list(:)`) 
        soil = no_value
        do i = 1, num_soils
            if (id_list(i) == soil_id) then
                soil = i
                exit
            end if
        end do
        
        if (soil /= no_value .and. layer <= db(soil)%num_layers) then
            db(soil)%thickness(layer) = thickness
            db(soil)%k_sat(layer)  = ksat
            db(soil)%t_sat(layer) = t_sat
            db(soil)%t_fc(layer)  = t_fc
            db(soil)%t_wp(layer)  = t_wp
            db(soil)%t_res(layer) = t_res
        end if
    end do
    do i = 1, num_soils
        db(i)%cn_group = 2 ! todo: add calculation, or read from file
    end do
    print *, 'Soil database successfully imported!'
    print *, itoa(num_soils), 'soil profiles were found, for a total of', itoa(sum(n_layers)), 'layers.'
    deallocate(id_list, n_layers)
end subroutine import_soil_db

subroutine import_irr_db(db) ! todo: actually read from file. Order entries so that id 1 is in position 1 of the array, and so on.
    type(irrigation_methods_database), allocatable, intent(out) :: db(:)
    allocate(db(1))
    db(1)%id = 1
    db(1)%above_canopy = .false.
    db(1)%fw = 1
    db(1)%irr_hours=[0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0.333, 0.334, 0.333, 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0.]
    db(1)%trigger = 0.5
    db(1)%eff = 0.6
end subroutine import_irr_db

end module mod_databases

!OLD version of import_crop_db, used during v3 testing.
!subroutine import_crop_db(db)  ! todo: tidy up
!    type(crop_properties_database), allocatable :: db(:)
!    integer :: unit, iostat, i, id, max_id, cn_class
!    character(len=64) :: path = 'Input/Crop/'
!    character(len=64) :: file_name = 'crop_parameters.txt'
!    character(len=128) :: full_path
!    real(rk) :: p_raw, root_distrib, lai_max, a
!    character(len=128) :: dummy
!
!    ! Determine the maximum crop id to allocate the array
!    full_path = trim(path)//trim(file_name)
!    open(newunit=unit, file=full_path, status="old", action="read", iostat=iostat)
!    if (iostat /= 0) then
!        print *, "Couldn't open file: ", file_name, " in folder ", path, ". Terminating..."
!        stop
!    end if
!    max_id = 0
!    read(unit, '(A)', iostat=iostat) dummy  ! Skip header
!    do
!        read(unit, *, iostat=iostat) dummy, id, cn_class, p_raw, root_distrib, lai_max, a
!        if (iostat /= 0) exit
!        if (id > max_id) max_id = id
!    end do
!    allocate(db(0:max_id)) ! Array is zero-indexed to allow for bare soil (id=0)
!    ! Initialize all entries to default values
!    do i = 1, max_id
!        db(i)%p_raw = no_value
!        db(i)%root_distrib = no_value
!        db(i)%lai_max = no_value
!        db(i)%cn_class = no_value
!        db(i)%a_intercept = no_value
!    end do
!    ! Second pass: Read the crop data and store it in the correct position
!    rewind(unit)
!    read(unit, '(A)', iostat=iostat) dummy  ! Skip header
!    do
!        read(unit, *, iostat=iostat) dummy, id, cn_class, p_raw, root_distrib, lai_max, a
!        if (iostat /= 0) exit
!        if (id >= 1 .and. id <= max_id) then
!            db(id)%p_raw = p_raw
!            db(id)%root_distrib = root_distrib
!            db(id)%lai_max = lai_max
!            db(id)%cn_class = cn_class
!            db(id)%a_intercept = a
!        else
!            print *, "Warning: Invalid crop id ", id, " found in file. Skipping..."
!        end if
!    end do
!    close(unit)
!    print *, "Crop database successfully imported!"
!   print *, itoa(max_id), 'crops were found, excluding default condition (bare soil).'
!    db(0)%cn_class = 1; db(0)%p_raw = 0.5; db(0)%root_distrib = 0.0; db(0)%lai_max = 0.0; db(0)%a_intercept = 0.0 ! default values for bare soil
!    crop_db = db
!end subroutine import_crop_db