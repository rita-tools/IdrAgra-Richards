! This module will hold 1)types, 2)global variables and 3)file-reading procedures
! that are related to databases (soil_db, crop_db, irr_db).
! Procedures will be as close as possible to original ones (cropcoeff v4, idragra v2),
! , to allow for parallel testing with v2.
! todo: implement!
module mod_databases
use mod_utility, only: no_value, rk, resize_array, fillMissingK, fillMissingL, itoa, ftoa, atoi, atof, atol, &
                     & replace_char, replace_str, remove_rep_char, split_string, lower_case, split_into_tokens
use mod_spacetime, only: date
use mod_settings, only: paths, options
implicit none
private
public :: soil_db, crop_db, irr_db, land_db, read_crop_par, crop_properties_database, import_databases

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
    real(rk) :: h_fixed                  ! amount of water to apply with each event when simulating fixed volume irrigation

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
    integer :: id

    logical :: is_irrig      ! irrigation is only triggered if .true.
    logical :: kcb_needs_adj ! If .true., kcb values will undergo FAO's correction (they are not valid for the simulation's climate)
    integer :: cn_class      ! 1 = bare soil, 2 = row crops, 3 = small grains, ...
    real(rk) :: p_raw        ! fraction of TAW that is readily available
    real(rk) :: root_distrib ! If 0, roots are distributed uniformly throughout the root depth. If > 0, upper layers have exponentially more roots. !todo: consider adding a second parameter, that reduces root density in the very top layer (e.g 50 mm)
    real(rk) :: a_intercept  ! used for empiric interception model

    integer :: sow_date_min
    real(rk) :: sow_temp
    integer :: sow_delay_max
    integer :: harv_date_max
    integer :: harv_n_max
    integer :: crops_overlap
    real(rk) :: temp_base
    real(rk) :: temp_cutoff

    logical :: does_vern        ! if .true., the crop responds to vernalization (and following parameters are relevant)
    real(rk) :: vern_min_temp
    real(rk) :: vern_max_temp
    real(rk) :: vern_fact_start
    integer :: vern_start_days
    integer :: vern_end_days
    real(rk) :: vern_slope      ! todo: verify whether this should be an integer (as in cropcoefv4 code) or real (as suggested by input files)

    integer :: photo_class   ! impact of photoperiod [0=Day-neutral plants, 1=Long-day plants, 2=Short-day plants]
    real(rk) :: photo_min_hrs ! day length threshold below (above) which no accumulation of physiological time occurs for long-day (short-day) crops
    real(rk) :: photo_max_hrs ! day length threshold above (below) which maximum accumulation of physiological time occurs for long-day (short-day) crops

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
    real(rk), allocatable :: cn_prog(:)     ! CN phenology progression. Follows a modified approach.
    reaL(rk), allocatable :: ky_prog(:)     ! Water stress coefficient progression. Follows a modified approach.
    real(rk), allocatable :: fc_prog(:)     ! Cover fraction progression. Follows a modified approach. Currently unused
    real(rk), allocatable :: r_stress(:)    ! plant stress resistance progression. Follows a modified approach. Currently unused
end type
type(crop_properties_database), allocatable :: crop_db(:) ! GLOBAL VARIABLE! Example call: p_raw = crop_db(crop_id)%p_raw

contains

! Generates the global variables soiL_db, crop_db, land_db and irr_db from input files
subroutine import_databases()
    character(len=32), allocatable :: crop_file_names(:)

    ! Import soil database
    call import_soil_db(soil_db) ! todo: pass file name and path as arguments
    print *, "Imported parameters for", itoa(size(soil_db)), "soil profiles"

    ! Import landuse database
    call import_landuse_db(land_db, crop_file_names)
    print *, "Imported parameters for", itoa(size(land_db)), "landuse classes"

    ! Import crop database
    call import_crop_db(crop_file_names, crop_db)
    print *, "Imported parameters for", itoa(size(crop_db)), "crops"

    ! Import irrigation database
    if (options%sim_mode /= 0) then
        call import_irr_db(irr_db)
        print *, "Imported parameters for", itoa(size(irr_db)), "irrigation methods"
    end if

end subroutine import_databases

! acts as a link between import_databases and read_crop_par (which is mostly unaltered from cropcoeff v4)
subroutine import_crop_db(crop_file_names, db)
    character(len=32), allocatable, intent(inout) :: crop_file_names(:)
    type(crop_properties_database), allocatable, intent(out) :: db(:)
    character(len=256) :: folder
    character(len=64) :: filename
    character(len=512) :: filepath
    integer :: i, id, ios, errorFlag, max_id, p
    logical :: found
    character(len=32), allocatable :: temp(:)

    folder = paths%crop_fold

    ! Ensure 0_empty_crop.tab is part of crop_file_names
    found = .false.
    do i = 1, size(crop_file_names)
        if (trim(crop_file_names(i)) == '0_empty_crop.tab') then
            found = .true.
            exit
        end if
    end do
    if (.not. found) then
        allocate(temp(size(crop_file_names)+1))
        temp(1:size(crop_file_names)) = crop_file_names
        temp(size(temp)) = '0_empty_crop.tab'
        deallocate(crop_file_names)
        allocate(crop_file_names(size(temp)))
        crop_file_names = temp
        deallocate(temp)
    end if

    ! Find the maximum crop id to allocate db
    max_id = -1
    do i = 1, size(crop_file_names)
        filename = trim(crop_file_names(i))
        p = scan(filename, '_')
        if (p > 1) then
            read(filename(:p-1), *, iostat=ios) id
            if (ios == 0 .and. id > max_id) max_id = id
        end if
    end do
    if (max_id < 0) then
        print *, "No valid crop files found in crop_file_names."
        allocate(db(0:-1))
        return
    end if

    allocate(db(0:max_id))

    ! Read each crop file and fill db(id)
    do i = 1, size(crop_file_names)
        filename = trim(crop_file_names(i))
        p = scan(filename, '_')
        if (p > 1) then
            read(filename(:p-1), *, iostat=ios) id
            if (ios == 0 .and. id >= 0 .and. id <= max_id) then
                filepath = trim(folder)//filename
                call read_crop_par(filepath, db(id), errorFlag)
                if (errorFlag /= 0) then
                    print *, 'Error reading crop parameter file: ', trim(filepath)
                end if
                db(id)%id = id
                db(id)%file_name = filename
                ! Optionally, extract crop name from filename (without id and extension)
                if (len_trim(filename) > p+4) then
                    db(id)%name = filename(p+1:len_trim(filename)-4)
                else
                    db(id)%name = filename(p+1:)
                end if
            end if
        else
            print *, 'Filename does not start with a number: ', trim(filename)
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
    character(len=512) :: line_content
    character(len=256) :: rubbish, buffer, val, label
    integer :: ncols, line, p, dummy_size

    ncols = -1
    line = 0
    errorFlag = 0
    dummy_size = 100

    open (file=trim(parFilePath), newunit=unit, status='old', action="read", iostat=ios)
    if (ios /= 0) then
        errorFlag = 1
        print *, "Error opening file", parFilePath, ". Verify that the file exists and is readable."
        print *, "Note that the file names in crop folder should match the ones in the landuse database."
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
        read (unit, '(A)', iostat=ios) line_content
        if (ios == 0) then
            line = line + 1
            call replace_char(line_content, achar(9),' ')
            line_content = remove_rep_char(line_content,' ')
            CALL split_string(line_content, '#', buffer, rubbish)
            CALL split_string(buffer, '=', label, val)
            label = lower_case(label)
            label = trim(label) ! clear whitespaces
            val = trim(val) ! clear whitespaces
            ! check end of table
            if  (label =='endtable') then
                ! stop reading table
                ncols=-1
            end if

            if (ncols==-1) then ! todo: can the write() approach be used instead (see mod_settings)?
                select case (label)
                    case('sowingdate_min')
                        crop%sow_date_min = atoi(val)
                    case('sowingdelay_max')
                        crop%sow_delay_max = atoi(val)
                    case('harvestdate_max')
                        crop%harv_date_max = atoi(val)
                    case('harvnum_max')
                        crop%harv_n_max = atoi(val)
                    case('cropsoverlap')
                        crop%crops_overlap = atoi(val)
                    case('tsowing')
                        crop%sow_temp = atof(val)
                    case('tdaybase')
                        crop%temp_base = atof(val)
                    case('tcutoff')
                        crop%temp_cutoff = atof(val)
                    case('vern')
                        crop%does_vern = atol(val)
                    case('tv_min')
                        crop%vern_min_temp = atof(val)
                    case('tv_max')
                        crop%vern_max_temp = atof(val)
                    case('vfmin')
                        crop%vern_fact_start = atof(val)
                    case('vstart')
                        crop%vern_start_days = atoi(val)
                    case('vend')
                        crop%vern_end_days = atoi(val)
                    case('vslope')
                        crop%vern_slope = atof(val)
                    case('ph_r')
                        crop%photo_class = atoi(val)
                    case('daylength_if')
                        crop%photo_min_hrs = atof(val)
                    case('daylength_ins')
                        crop%photo_max_hrs = atof(val)
                    case('wp')
                        crop%wat_prod = atof(val)
                    case('fsink')
                        crop%k_sink = atof(val)
                    case('tcrit_hs')
                        crop%temp_crit = atof(val)
                    case('tlim_hs')
                        crop%temp_lim = atof(val)
                    case('hi')
                        crop%hi = atof(val)
                    case('kyt')
                        crop%kyT = atof(val)
                    case('ky1')
                        crop%ky1 = atof(val)
                    case('ky2')
                        crop%ky2 = atof(val)
                    case('ky3')
                        crop%ky3 = atof(val)
                    case('ky4')
                        crop%ky4 = atof(val)
                    case('praw')
                        val = trim(replace_str(val,'*',trim(ftoa(no_value))))
                        read(val,*,iostat=ie) crop%p_raw
                    case('ainterception')
                        crop%a_intercept = atof(val)
                    case('cl_cn')
                        crop%cn_class = atoi(val)
                    case('irrigation')
                        crop%is_irrig = atol(val)
                    case('adj_flag')
                        crop%kcb_needs_adj = atol(val)
                    case('root_distrib') ! <------------- v3 addition!
                        crop%root_distrib = atof(val)
                    case('gdd kcb lai hc sr')
                        ! start reading 5xcols table
                        ncols = 5
                        i=1
                    case('gdd kcb lai hc sr cn')
                        ! start reading 6xcols table
                        ncols = 6
                        i=1
                    case('gdd kcb lai hc sr cn fc')
                        ! start reading 7xcols table
                        ncols = 7
                        i=1
                    case('gdd kcb lai hc sr cn fc r_stress')
                        ! start reading 8xcols table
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
                        write (val, "(I2)") line
                    CASE DEFAULT
                        print *, "WARNING: Unrecognized variable in crop file", parFilePath,": ",label
                end select
            elseif (ncols == 5) then
                !print *,'read row 5',trim(label)
                val = trim(replace_str(label,'*',trim(ftoa(no_value))))
                read(val,*,iostat=ie) crop%gdd_prog(i), crop%kcb_prog(i), crop%lai_prog(i), crop%height_prog(i), crop%root_z_prog(i)
                crop%cn_prog(i) = no_value
                crop%fc_prog(i) = no_value
                crop%r_stress(i) = 0.0D0
                crop%ky_prog(i) = no_value
                i=i+1
            ELSEif (ncols == 6) then
                !print *,'read row 6'
                val = trim(replace_str(label,'*',trim(ftoa(no_value))))
                read(val,*) crop%gdd_prog(i), crop%kcb_prog(i), crop%lai_prog(i), crop%height_prog(i), crop%root_z_prog(i),crop%cn_prog(i)
                crop%fc_prog(i) = no_value
                crop%r_stress(i) = 0.0D0
                crop%ky_prog(i) = no_value
                i=i+1
            ELSEif (ncols == 7) then
                !print *,'read row 7'
                val = trim(replace_str(label,'*',trim(ftoa(no_value))))
                read(val,*) crop%gdd_prog(i), crop%kcb_prog(i), crop%lai_prog(i), crop%height_prog(i), crop%root_z_prog(i),crop%cn_prog(i),crop%fc_prog(i)
                crop%r_stress(i) = 0.0D0
                crop%ky_prog(i) = no_value
                i=i+1
            ELSEif (ncols == 8) then
                !print *,'read row 8'
                val = trim(replace_str(label,'*',trim(ftoa(no_value))))
                read(val,*) crop%gdd_prog(i), crop%kcb_prog(i), crop%lai_prog(i), crop%height_prog(i), crop%root_z_prog(i),&
                                crop%cn_prog(i),&
                                crop%fc_prog(i),&
                                crop%r_stress(i)
                crop%ky_prog(i) = no_value
                i=i+1
            ELSEif (ncols == 9) then
                !print *,'read row 9'
                val = trim(replace_str(label,'*',trim(ftoa(no_value))))
                read(val,*) crop%gdd_prog(i), crop%kcb_prog(i), crop%lai_prog(i), crop%height_prog(i), crop%root_z_prog(i),&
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

    ! cover fraction also follows a special approach (unlike lai, height etc which use GDD)
    ! In this case,

end subroutine read_crop_par

subroutine import_soil_db(db)
    type(soil_properties_database), allocatable, intent(out) :: db(:)
    integer :: unit, iostat, i, num_soils = 0
    integer, allocatable :: id_list(:), n_layers(:)
    integer :: soil_id, layer, soil
    real(rk) :: thickness, ksat, t_sat, t_fc, t_wp, t_res
    character(len=256) :: path
    character(len=32) :: file_name
    character(len=288) :: full_path

    path = paths%soil_fold
    file_name = paths%soil_db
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

    rewind(unit) ! Second pass: stores data
    read(unit, *) ! Skip header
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
    deallocate(id_list, n_layers)
end subroutine import_soil_db

subroutine import_irr_db(db)
    type(irrigation_methods_database), allocatable, intent(out) :: db(:)
    character(len=256) :: full_path, line, filename, method_path
    character(len=256), allocatable :: filelist(:)
    integer :: unit, ios, n_methods, i, idx, max_id, p
    logical :: in_list

    full_path = trim(paths%irr_fold) // trim(paths%irr_methods_list)
    open(newunit=unit, file=full_path, status='old', action='read', iostat=ios)
    if (ios /= 0) then
        print *, "Error opening irrigation methods master file: ", trim(full_path)
        stop
    end if

    ! Reads the names of irrigation method files and stores them in filelist()
    in_list = .false.
    n_methods = 0
    allocate(filelist(99)) ! assume max 99 methods
    do
        read(unit, '(A)', iostat=ios) line
        if (ios /= 0) exit
        if (index(lower_case(line), 'list') > 0) then
            in_list = .true.
            cycle
        end if
        if (in_list) then
            if (index(lower_case(line), 'endlist') > 0) exit
            line = trim(line)
            if (line /= '') then
                n_methods = n_methods + 1
                filelist(n_methods) = line
            end if
        end if
    end do
    close(unit)
    if (n_methods == 0) then
        print *, "No irrigation method files found in master file."
        stop
    end if

    ! 2. Find max id for allocation
    max_id = -1
    do i = 1, n_methods
        filename = trim(filelist(i))
        p = scan(filename, '_')
        if (p > 1) then
            read(filename(:p-1), *, iostat=ios) idx
            if (ios == 0 .and. idx > max_id) max_id = idx
        end if
    end do
    if (max_id < 1) then
        print *, "No valid irrigation method IDs found."
        stop
    end if

    allocate(db(1:max_id))

    ! Reads each irrigation method file
    do i = 1, n_methods
        filename = trim(filelist(i))
        p = scan(filename, '_')
        if (p > 1) then
            read(filename(:p-1), *, iostat=ios) idx
            if (ios == 0 .and. idx >= 1 .and. idx <= max_id) then
                method_path = trim(paths%irr_fold) // filename
                call read_irr_method_file(method_path, db(idx))
                db(idx)%id = idx
            else
                print *, "Invalid irrigation method file name: ", filename
            end if
        else
            print *, "Irrigation method file name does not start with a number: ", filename
        end if
    end do

    deallocate(filelist)
end subroutine import_irr_db

subroutine read_irr_method_file(filename, irr)
    character(len=*), intent(in) :: filename
    type(irrigation_methods_database), intent(inout) :: irr

    character(len=256) :: line, label, val
    integer :: unit, ios, is_hour, hour, line_n, split
    irr%irr_hours = 0.0
    irr%above_canopy = .false.
    irr%fw = 1.0
    irr%trigger = 0.5
    irr%eff = 0.6
    irr%h_fixed = 0.0

    open(newunit=unit, file=filename, status='old', action='read', iostat=ios)
    if (ios /= 0) then
        print *, "Error opening irrigation method file: ", trim(filename)
        return
    end if

    do while (ios == 0)
        read(unit, '(A)', iostat=ios) line
        if (ios /= 0) exit
        line_n = line_n + 1
        line = trim(line)

        ! Skips line if it is empty or starts with a comment
        if (line == '' .or. line(1:1) == '#') cycle

        ! Discards trailing comments
        split = scan(line, '#')
        if (split /= 0) line = line(1:split-1) ! comment = line(split+1:)
        line = trim(line)
        if (line == '') cycle

        ! Identifies variable's label and value
        split = scan(line, '=')
        if (split /= 0) then
            label = adjustl(line(1:split-1))
            val = adjustl(line(split+1:))
        else
            cycle
        end if

        ! If label can be read as an integer (i.e. iostat=0),
        ! , it's assumed to represent an hour in irrigation run time
        read (label, *, iostat=is_hour) hour
        if (is_hour == 0 .and. hour >= 1 .and. hour <= 24) then ! todo: make sure that iostat =/ 0 doesn't cause issues
            read (val, *, iostat=is_hour) irr%irr_hours(hour)
            cycle
        end if

        select case (lower_case(trim(label)))
            case('id')
                read(val, *, iostat=ios) irr%id
            case('fw')
                read(val, *, iostat=ios) irr%fw
            case('k_stress')
                read(val, *, iostat=ios) irr%trigger
            case('eff')
                read(val, *, iostat=ios) irr%eff
            case('qadaq')
                irr%h_fixed = atof(val)
            case('interceptionflag')
                if (index(val, 'T') > 0 .or. index(val, 't') > 0) then
                    irr%above_canopy = .true.
                else
                    irr%above_canopy = .false.
                end if
            case default
                print *, "WARNING: Unrecognized variable in irrigation method file", trim(filename), ": ", trim(label)
        end select
    end do
    close(unit)
end subroutine read_irr_method_file

subroutine import_landuse_db(db, crop_file_names)
    type(landuse_properties_database), allocatable, intent(out) :: db(:)
    character(len=32), allocatable, intent(out) :: crop_file_names(:)
    character(len=256) :: path
    character(len=32) :: file_name
    character(len=288) :: full_path
    integer :: unit, ios, id, max_id, n_crops, j, nfields, i, nfiles, p, file_num
    character(len=256) :: line, clean_line
    character(len=32) :: tokens(20) ! assuming max 20 fields per line
    logical :: is_urb, is_wild
    character(len=256), allocatable :: temp_crop_files(:)
    integer :: found

    path = paths%land_fold
    file_name = paths%land_db
    full_path = trim(path)//trim(file_name)

    ! First pass: find max id and count unique crop file names
    open(newunit=unit, file=full_path, status='old', action='read', iostat=ios)
    if (ios /= 0) then
        print *, "Couldn't open file: ", file_name, " in folder ", path, ". Terminating..."
        stop
    end if
    read(unit, '(A)', iostat=ios) line ! skip header
    max_id = 0
    nfiles = 0
    allocate(temp_crop_files(99))
    do
        read(unit, '(A)', iostat=ios) line
        if (ios /= 0) exit
        call replace_char(line, char(9), ' ')
        clean_line = remove_rep_char(line, ' ')
        call split_into_tokens(clean_line, tokens, nfields)
        id = atoi(tokens(1))
        if (id > max_id) max_id = id
        ! Collect unique crop file names (fields 4 and up)
        do j = 4, nfields
            if (len_trim(tokens(j)) > 0 .and. trim(tokens(j)) /= '*' ) then
                found = 0
                do i = 1, nfiles
                    if (trim(temp_crop_files(i)) == trim(tokens(j))) then
                        found = 1
                        exit
                    end if
                end do
                if (found == 0) then
                    nfiles = nfiles + 1
                    temp_crop_files(nfiles) = trim(tokens(j))
                end if
            end if
        end do
    end do

    allocate(crop_file_names(nfiles))
    do i = 1, nfiles
        crop_file_names(i) = trim(temp_crop_files(i))
    end do
    deallocate(temp_crop_files)

    allocate(db(0:max_id))
    rewind(unit)
    ! Second pass: fill db and store crop indices

    read(unit, '(A)', iostat=ios) line ! skip header
    do
        read(unit, '(A)', iostat=ios) line
        if (ios /= 0) exit
        call replace_char(line, char(9), ' ')
        clean_line = remove_rep_char(line, ' ')
        call split_into_tokens(clean_line, tokens, nfields)
        id = atoi(tokens(1))
        if (id < 0 .or. id > max_id) cycle

        is_urb  = atol(tokens(2))
        is_wild = atol(tokens(3))

        ! Count crops (fields 4 and up, non-empty and not '*')
        n_crops = 0
        do j = 4, nfields
            if (len_trim(tokens(j)) > 0 .and. trim(tokens(j)) /= '*') n_crops = n_crops + 1
        end do
        if (allocated(db(id)%crop_ids)) deallocate(db(id)%crop_ids)
        allocate(db(id)%crop_ids(n_crops))

        n_crops = 0
        do j = 4, nfields ! from crop_1 to crop_n
            if (len_trim(tokens(j)) > 0 .and. trim(tokens(j)) /= '*') then
                n_crops = n_crops + 1
                ! Find index in crop_file_names
                do i = 1, size(crop_file_names)
                    if (trim(crop_file_names(i)) == trim(tokens(j))) then
                        ! Extract the file number (numeric prefix before '_')
                        p = scan(crop_file_names(i), '_')
                        if (p > 1) then
                            read(crop_file_names(i)(:p-1), *, iostat=ios) file_num
                            if (ios == 0) then
                                db(id)%crop_ids(n_crops) = file_num
                            else
                                db(id)%crop_ids(n_crops) = -1 ! or handle error
                            end if
                        else ! '_' not found in filename
                            print *, "Unexpected crop file. Make sure that all crop files start with x_, where x is crop number."
                            print *, "Also check crop references in the landuse database - they should match the crop filename."
                            print *, "Program will terminate..."
                            stop
                        end if
                        exit
                    end if
                end do
            end if
        end do
        db(id)%is_wild = is_wild
        db(id)%is_urban = is_urb
    end do
    close(unit)
end subroutine import_landuse_db

end module mod_databases