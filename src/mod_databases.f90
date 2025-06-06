! This module will hold 1)types, 2)global variables and 3)file-reading procedures
! that are related to databases (soil_db, crop_db, irr_db).
! Procedures will be as close as possible to original ones (cropcoeff v4, idragra v2),
! , to allow for parallel testing with v2.
! todo: implement!
module mod_databases
use mod_utility, only: no_value, rk, resize_array, fillMissingK, fillMissingL, itoa, ftoa, atoi, atof, atol, &
                     & replace_char, replace_str, remove_rep_char
use mod_spacetime, only: date
implicit none
private
public :: soil_db, crop_db, irr_db, read_crop_par, crop_properties_database, import_databases

! todo: make sure that all database entries are ordered so that their id is the same as their position in the array
! This makes looking up parameters effortless.

type soil_properties_database
    integer :: num_layers                 ! number of layers in the profile.
    integer :: cn_group                   ! used in CN table. A=1, B=2, C=3, D=4.
    real(rk), allocatable :: thickness(:) ! thickness of the layer (mm). Size is equal to the number of layers.
    real(rk), allocatable :: k_sat(:)     ! volumetric water content (-) at saturation. Size is equal to the number of layers.
    real(rk), allocatable :: t_sat(:)     ! volumetric water content (-) at saturation. Size is equal to the number of layers.
    real(rk), allocatable :: t_fc(:)      ! volumetric water content (-) at field capacity. Size is equal to the number of layers.
    real(rk), allocatable :: t_wp(:)      ! volumetric water content (-) at wilting point. Size is equal to the number of layers.
    real(rk), allocatable :: t_res(:)     ! residual volumetric water content (-). Size is equal to the number of layers.
end type
type(soil_properties_database), allocatable :: soil_db(:) !GLOBAL VARIABLE! example call: ksat = soil_db(soil_id)%ksat(layer_n)

type irrigation_methods_database
    integer :: id                        ! 1=Surface, 2=Sprinkler, 3=Micro, 4=Flood
    logical :: above_canopy              ! If .true., irrigation water can be intercepted by vegetation.
    real(rk) :: fw                       ! fraction of soil surface that is wet during irrigation
    real(rk), dimension(24) :: irr_hours ! fraction of daily irrigation that is delivered each hour of the day
    real(rk) :: trigger                  ! fraction of RAW that needs to be depleted for irrigation to begin
    real(rk) :: eff                      ! estimated ratio between evapotranspirable water and irrigation amount. The lower it is, the more water the model will apply.
                                           ! e.g. to increase soil mositure by 50 mm, if eff=0.8, the model will apply 62.5 mm; actual losses are not affected by this value.
end type
type(irrigation_methods_database), allocatable :: irr_db(:) ! GLOBAL VARIABLE! Example call: eff = irr_db(irr_method)%eff

type landuse_properties_database
    integer, allocatable :: crop_ids(:) ! crops grown in a year in this landuse. mod_cropcoeff uses this information to build crop_ts%id.
    logical :: is_wild                  ! todo: implement?
    logical :: is_urban                 ! todo: implement?
    ! other possible properties include irrigation possibilities (e.g., are there pressurized systems?), drainage systems,
    ! , ... i.e. anything that is 'static' and not related to a specific crop.
    ! While this sort of information could also fit in the "cell_info" type, its tidier to have it here, and avoids too many repetitions.
end type
type(landuse_properties_database), allocatable :: land_db(:) ! GLOBAL VARIABLE! Example call: is_farm = landuse_db(landuse_id)%is_farm

type crop_properties_database
    character(len=64) :: name
    character(len=64) :: file_name
    logical :: is_irrig      ! irrigation is only triggered if .true.
    logical :: kcb_needs_adj ! If .true., kcb values will undergo FAO's correction (they are not valid for the simulation's climate)
    integer :: cn_class      ! 1 = bare soil, 2 = row crops, 3 = small grains, ...
    real(rk) :: p_raw        ! fraction of TAW that is readily available
    real(rk) :: root_distrib ! If 0, roots are distributed uniformly throughout the root depth. If > 0, upper layers have exponentially more roots. !todo: consider adding a second parameter, that reduces root density in the very top layer (e.g 50 mm)
    real(rk) :: a_intercept  ! used for empiric interception model

    real(rk) :: sow_date_min
    real(rk) :: sow_temp
    real(rk) :: sow_delay_max
    real(rk) :: harv_date_max
    real(rk) :: harv_n_max
    integer :: crops_overlap
    real(rk) :: temp_base
    real(rk) :: temp_cutoff

    logical :: does_vern        ! if .true., the crop responds to vernalization
    real(rk) :: vern_min_temp
    real(rk) :: vern_max_temp
    real(rk) :: vern_fact_start
    integer :: vern_start_days
    integer :: vern_end_days
    real(rk) :: vern_slope

    integer :: photo_class   ! impact of photoperiod [0=Day-neutral plants, 1=Long-day plants, 2=Short-day plants]
    integer :: photo_min_hrs ! day length threshold below (above) which no accumulation of physiological time occurs for long-day (short-day) crops
    integer :: photo_max_hrs ! day length threshold above (below) which maximum accumulation of physiological time occurs for long-day (short-day) crops

    real(rk) :: wat_prod           ! water productivity (kg/m3)
    real(rk) :: k_sink             ! crop sink strength coefficient
    real(rk) :: temp_crit          ! critical temperature threshold for heat stress [°C]
    real(rk) :: temp_lim           ! limit temperature threshold for heat stress[°C] 
    real(rk) :: hi                 ! harvest index
    real(rk) :: kyt                ! water stress coefficient overall
    real(rk) :: ky1, ky2, ky3, ky4 ! water stress coefficients at ini, dev, mid, end stages

    real(rk), allocatable :: gdd_prog(:)    ! GDD thresholds used to simulate lai, kcb, height and root depth progression.
    real(rk), allocatable :: lai_prog(:)    ! lai values (m/m) at each GDD threshold
    real(rk), allocatable :: kcb_prog(:)    ! kcb values at each GDD threshold
    real(rk), allocatable :: height_prog(:) ! height (m) at each GDD threshold
    real(rk), allocatable :: root_z_prog(:) ! root depth (m) at each GDD threshold
    real(rk), allocatable :: cn_prog(:)
    reaL(rk), allocatable :: ky_prog(:)
    real(rk), allocatable :: fc_prog(:)
    real(rk), allocatable :: r_stress(:)
end type
type(crop_properties_database), allocatable :: crop_db(:) ! GLOBAL VARIABLE! Example call: p_raw = crop_db(crop_id)%p_raw

contains

! Generates the global variables soiL_db, crop_db, land_db and irr_db from input files
subroutine import_databases(system)
    character(len=*), intent(in) :: system ! 'windows'

    ! Import soil database
    call import_soil_db(soil_db) ! todo: pass file name and path as arguments

    ! Import crop database
    call import_crop_db(system, crop_db)

    ! Import landuse database
    call import_landuse_db(land_db)

    ! Import irrigation database
    call import_irr_db(irr_db)

end subroutine import_databases

! acts as a link between import_databases and read_crop_par (which is mostly unaltered from cropcoeff v4)
subroutine import_crop_db(system, db)
    character(len=*), intent(in) :: system ! 'windows'...
    type(crop_properties_database), allocatable, intent(out) :: db(:)
    character(len=256), parameter :: folder = 'Input/Crop/'
    character(len=256) :: cmd, line, filename, filepath
    integer, allocatable :: crop_id(:)
    integer :: i, n, ios, errorFlag, unit, prefix, max_idx
    character(len=256), allocatable :: files(:)

    ! List all .tab files in the folder using system command ! todo: switch to a version without system-depdendent commands
    if (system == 'windows') cmd = 'dir /b "'//trim(folder)//'*.tab" > crop_file_list.txt'
    if (system /= 'windows') cmd = 'ls -1 "'//trim(folder)//'*.tab" > crop_file_list.txt'
    call execute_command_line(cmd)

    ! Count number of files
    open(newunit=unit, file='crop_file_list.txt', status='old', action='read', iostat=ios)
    if (ios /= 0) then
        print *, "Could not open crop_file_list.txt (it's a temporary file created at runtime in the crop folder)"
        stop
    end if

    n = 0
    do
        read(unit, '(A)', iostat=ios) line
        if (ios /= 0) exit
        n = n + 1
    end do
    rewind(unit)
    allocate(files(n), crop_id(n))

    ! Read filenames and extract crop ids
    do i = 1, n
        read(unit, '(A)', iostat=ios) filename
        files(i) = trim(filename)
        ! Extract the number at the start of the filename
        read(files(i)(:scan(files(i),'_')-1), *, iostat=ios) prefix
        if (ios /= 0) then
            print *, 'Filename does not start with a number: ', trim(files(i))
            prefix = -1
        end if
        crop_id(i) = prefix
    end do
    close(unit)
    call execute_command_line('del crop_file_list.txt')

    ! Find the maximum id to allocate crop_db
    max_idx = maxval(crop_id)
    allocate(db(0:max_idx))

    ! Read each file into the correct crop_db slot
    do i = 1, n
        if (crop_id(i) >= 0) then
            filepath = trim(folder)//trim(files(i))
            call read_crop_par(filepath, db(crop_id(i)), errorFlag)
            if (errorFlag /= 0) then
                print *, 'Error reading crop parameter file: ', trim(filepath)
            end if
        end if
    end do
end subroutine import_crop_db

! read_crop parameters file (from cropcoeffv4)
    ! Reads from the file "cropname.tab" info to initialize an element of the array "crops"
subroutine read_crop_par(parFilePath, crop, errorFlag)

    ! INOUT: aCrop -> An element of type <crop>. Info read are put here
    ! OUT: ErrorFlag -> 0 if no error occurs
    CHARACTER(len=*), intent(in) :: parFilePath
    type(crop_properties_database), intent(inout) :: crop
    integer, intent(out) :: errorFlag

    integer :: i, unit, ios, ie ! To iter and check for errors
    character(len=256) :: rubbish ! To read and (eventually) throw away char
    character(len=256) :: buffer, label
    integer :: ncols, line, p, dummy_size

    ncols = -1
    line = 0
    errorFlag = 0
    dummy_size = 100

    open (file=trim(parFilePath), newunit=unit, status='old', action="read", iostat=ios)
    if (ios /= 0) then
        errorFlag = 1
        call print_message(errorFlag,"mod_io_file","read_crop_par","Error opening file",&
                & parFilePath)
    end if

    p = scan(parFilePath, '/',.true.)
    crop%name = parFilePath(p+1:)
    p = scan(crop%name, '.',.true.)
    crop%name = crop%name(1:p-1)
    crop%file_name = parFilePath

    allocate(crop%gdd_prog(dummy_size), crop%kcb_prog(dummy_size), crop%lai_prog(dummy_size), crop%height_prog(dummy_size) &
            & , crop%root_z_prog(dummy_size), crop%ky_prog(dummy_size), crop%cn_prog(dummy_size), crop%fc_prog(dummy_size) &
            & , crop%r_stress(dummy_size))

    ! init variable
    crop%r_stress = no_value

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
                        crop%sow_date_min = atoi(buffer)
                    case('sowingdelay_max')
                        crop%sow_delay_max = atoi(buffer)
                    case('harvestdate_max')
                        crop%harv_date_max = atoi(buffer)
                    case('harvnum_max')
                        crop%harv_n_max = atoi(buffer)
                    case('cropsoverlap')
                        crop%crops_overlap = atoi(buffer)
                    case('tsowing')
                        crop%sow_temp = atof(buffer)
                    case('tdaybase')
                        crop%temp_base = atof(buffer)
                    case('tcutoff')
                        crop%temp_cutoff = atof(buffer)
                    case('vern')
                        crop%does_vern = atol(buffer)
                    case('tv_min')
                        crop%vern_min_temp = atof(buffer)
                    case('tv_max')
                        crop%vern_max_temp = atof(buffer)
                    case('vfmin')
                        crop%vern_fact_start = atof(buffer)
                    case('vstart')
                        crop%vern_start_days = atoi(buffer)
                    case('vend')
                        crop%vern_end_days = atoi(buffer)
                    case('vslope')
                        crop%vern_slope = atof(buffer)
                    case('ph_r')
                        crop%photo_class = atoi(buffer)
                    case('daylength_if')
                        crop%photo_min_hrs = atoi(buffer)
                    case('daylength_ins')
                        crop%photo_max_hrs = atoi(buffer)
                    case('wp')
                        crop%wat_prod = atof(buffer)
                    case('fsink')
                        crop%k_sink = atof(buffer)
                    case('tcrit_hs')
                        crop%temp_crit = atof(buffer)
                    case('tlim_hs')
                        crop%temp_lim = atof(buffer)
                    case('hi')
                        crop%hi = atof(buffer)
                    case('kyt')
                        crop%kyT = atof(buffer)
                    case('ky1')
                        crop%ky1 = atof(buffer)
                    case('ky2')
                        crop%ky2 = atof(buffer)
                    case('ky3')
                        crop%ky3 = atof(buffer)
                    case('ky4')
                        crop%ky4 = atof(buffer)
                    case('praw')
                        buffer = trim(replace_str(buffer,'*',trim(ftoa(no_value))))
                        read(buffer,*,iostat=ie) crop%p_raw
                    case('ainterception')
                        crop%a_intercept = atof(buffer)
                    case('cl_cn')
                        crop%cn_class = atoi(buffer)
                    case('irrigation')
                        crop%is_irrig = atol(buffer)
                    case('adj_flag')
                        crop%kcb_needs_adj = atol(buffer)
                    !case('ke') ![obsolete]
                    !    aCrop%Ke = string_to_real(buffer)
                    !case('kt') ![obsolete]
                    !    aCrop%Kt = string_to_real(buffer)
                    !case('rft') ![obsolete]
                    !    crop%RFt = atof(buffer)
                    case('root_distrib')
                        crop%root_distrib = atof(buffer)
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
                buffer = trim(replace_str(label,'*',trim(ftoa(no_value))))
                read(buffer,*,iostat=ie) crop%gdd_prog(i), crop%kcb_prog(i), crop%lai_prog(i), crop%height_prog(i), crop%root_z_prog(i)
                crop%cn_prog(i) = no_value
                crop%fc_prog(i) = no_value
                crop%r_stress(i) = 0.0D0
                crop%ky_prog(i) = no_value
                i=i+1
            ELSEif (ncols == 6) then
                !print *,'read row 6'
                buffer = trim(replace_str(label,'*',trim(ftoa(no_value))))
                read(buffer,*) crop%gdd_prog(i), crop%kcb_prog(i), crop%lai_prog(i), crop%height_prog(i), crop%root_z_prog(i),crop%cn_prog(i)
                crop%fc_prog(i) = no_value
                crop%r_stress(i) = 0.0D0
                crop%ky_prog(i) = no_value
                i=i+1
            ELSEif (ncols == 7) then
                !print *,'read row 7'
                buffer = trim(replace_str(label,'*',trim(ftoa(no_value))))
                read(buffer,*) crop%gdd_prog(i), crop%kcb_prog(i), crop%lai_prog(i), crop%height_prog(i), crop%root_z_prog(i),crop%cn_prog(i),crop%fc_prog(i)
                crop%r_stress(i) = 0.0D0
                crop%ky_prog(i) = no_value
                i=i+1
            ELSEif (ncols == 8) then
                !print *,'read row 8'
                buffer = trim(replace_str(label,'*',trim(ftoa(no_value))))
                read(buffer,*) crop%gdd_prog(i), crop%kcb_prog(i), crop%lai_prog(i), crop%height_prog(i), crop%root_z_prog(i),&
                                crop%cn_prog(i),&
                                crop%fc_prog(i),&
                                crop%r_stress(i)
                crop%ky_prog(i) = no_value
                i=i+1
            ELSEif (ncols == 9) then
                !print *,'read row 9'
                buffer = trim(replace_str(label,'*',trim(ftoa(no_value))))
                read(buffer,*) crop%gdd_prog(i), crop%kcb_prog(i), crop%lai_prog(i), crop%height_prog(i), crop%root_z_prog(i),&
                                        crop%cn_prog(i),&
                                        crop%fc_prog(i),&
                                        crop%r_stress(i),&
                                        crop%ky_prog(i)
                i=i+1
            end if
        end if
    end do

    close(unit)

    ! resize parameters array
    call resize_array(crop%gdd_prog,i)
    call resize_array(crop%kcb_prog,i)
    call resize_array(crop%lai_prog,i)
    call resize_array(crop%height_prog,i)
    call resize_array(crop%root_z_prog,i)
    call resize_array(crop%ky_prog,i)
    call resize_array(crop%cn_prog,i)
    call resize_array(crop%fc_prog,i)
    call resize_array(crop%r_stress,i)

    ! replace nodata with interpolated values
    crop%kcb_prog = fillMissingL(crop%kcb_prog, crop%gdd_prog)
    crop%lai_prog = fillMissingL(crop%lai_prog, crop%gdd_prog)
    crop%height_prog = fillMissingL(crop%height_prog, crop%gdd_prog)
    crop%root_z_prog = fillMissingL(crop%root_z_prog, crop%gdd_prog)
    crop%ky_prog = fillMissingL(crop%ky_prog, crop%gdd_prog)
    crop%fc_prog = fillMissingL(crop%fc_prog, crop%gdd_prog)
    crop%r_stress = fillMissingL(crop%r_stress) ! use linear because plant stress resistance can gradually change according to the maturity
    
    ! adjust CN
    do i=1, size(crop%kcb_prog)
        if (crop%cn_prog(i) == no_value) then
            crop%cn_prog(i) = 1.
            if (crop%kcb_prog(i) == 0.) crop%cn_prog(i) = 0.
            if (crop%kcb_prog(i) >= 0.45) crop%cn_prog(i) = 2.
        end if
    end do

    ! TODO: check if this method is correct
    crop%ky_prog(1) = crop%ky1 ! start phase
    crop%ky_prog(size(crop%ky_prog)) = crop%ky4  ! ending phase
    do i=1, size(crop%kcb_prog)
        if (crop%ky_prog(i) == no_value) then
            if (crop%kcb_prog(i) < 0.45) crop%ky_prog(i) = crop%ky2 ! in the low-middle development
            if (crop%kcb_prog(i) >= 0.45) crop%ky_prog(i) = crop%ky3 ! in the high-middle development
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
    allocate(id_list(9999), n_layers(9999))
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

subroutine import_landuse_db(db)
    use mod_utility, only: atoi, atol, replace_char, remove_rep_char
    implicit none
    type(landuse_properties_database), allocatable, intent(out) :: db(:)
    character(len=256), parameter :: path = 'Input/Landuse/Landuse.txt'
    integer :: unit, ios, id, max_id, n_crops, j, nfields
    character(len=256) :: line, clean_line
    character(len=32) :: tokens(10)
    logical :: is_urb, is_farm

    ! First pass: find max id
    open(newunit=unit, file=path, status='old', action='read', iostat=ios)
    if (ios /= 0) then
        print *, "Could not open landuse file: ", trim(path)
        stop
    end if
    read(unit, '(A)', iostat=ios) line ! skip header
    max_id = 0
    do
        read(unit, '(A)', iostat=ios) line
        if (ios /= 0) exit
        call replace_char(line, char(9), ' ')           ! tabs to spaces
        clean_line = remove_rep_char(line, ' ')         ! collapse spaces
        call split_space(clean_line, tokens, nfields)
        id = atoi(tokens(1))
        if (id > max_id) max_id = id
    end do
    close(unit)

    allocate(db(0:max_id))

    ! Second pass: fill db
    open(newunit=unit, file=path, status='old', action='read', iostat=ios)
    read(unit, '(A)', iostat=ios) line ! skip header
    do
        read(unit, '(A)', iostat=ios) line
        if (ios /= 0) exit
        call replace_char(line, char(9), ' ')
        clean_line = remove_rep_char(line, ' ')
        call split_space(clean_line, tokens, nfields)
        id = atoi(tokens(1))
        if (id < 0 .or. id > max_id) cycle

        is_urb  = atol(tokens(2))
        is_farm = atol(tokens(3))

        ! Count crops (fields 4 and up, non-empty)
        n_crops = 0
        do j = 4, nfields
            if (len_trim(tokens(j)) > 0) n_crops = n_crops + 1
        end do
        if (allocated(db(id)%crop_ids)) deallocate(db(id)%crop_ids)
        allocate(db(id)%crop_ids(n_crops))
        n_crops = 0
        do j = 4, nfields
            if (len_trim(tokens(j)) > 0) then
                n_crops = n_crops + 1
                db(id)%crop_ids(n_crops) = atoi(tokens(j))
            end if
        end do
        db(id)%is_wild  = .false. ! not in file, set default
        db(id)%is_urban = is_urb
    end do
    close(unit)
end subroutine import_landuse_db

! Helper: splits a space-separated line into tokens
subroutine split_space(line, tokens, nfields)
    character(len=*), intent(in) :: line
    character(len=*), dimension(:), intent(out) :: tokens
    integer, intent(out) :: nfields
    integer :: p1, p2, ntok
    ntok = 0
    p1 = 1
    do
        p2 = index(line(p1:), ' ')
        if (p2 == 0) then
            ntok = ntok + 1
            tokens(ntok) = adjustl(line(p1:))
            exit
        else
            ntok = ntok + 1
            tokens(ntok) = adjustl(line(p1:p1+p2-2))
            p1 = p1 + p2
        end if
        if (ntok >= size(tokens)) exit
    end do
    nfields = ntok
end subroutine split_space

end module mod_databases

!OLD version of import_crop_db, used during v3 testing.
!subroutine import_crop_db(db)  ! todo: remove after new version is tested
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