! This module will hold 1)types, 2)global variables and 3)file-reading procedures
! that are related to databases (soil_db, crop_db, irr_db).
! Procedures will be as close as possible to original ones (cropcoeff v4, idragra v2),
! , to allow for parallel testing with v2.
! todo: implement!
module mod_databases
use mod_utility, only: no_value, rk, resize_array, fillMissingK, fillMissingL, itoa, ftoa, atoi, atof, atol, &
                     & replace_char, replace_str, remove_rep_char, lower_case, split_into_tokens, &
                     & parse_input_line, pause_and_stop, open_input_file, assign_token
use mod_spacetime, only: date
use mod_settings, only: paths, options, arg
implicit none
private
public :: soil_db, crop_db, irr_db, land_db, read_crop_file, crop_properties_database, import_databases

! todo: make sure that all database entries are ordered so that their id is the same as their position in the array
! This makes looking up parameters effortless.

type soil_properties_database
    integer :: id
    integer :: num_layers                 ! number of layers in the profile.
    integer :: cn_group                   ! used in CN table. A=1, B=2, C=3, D=4.
    real(rk), allocatable :: thickness(:) ! thickness of the layer (mm). Size is equal to the number of layers.
    real(rk), allocatable :: k_sat(:)     ! saturated hydraulic conductivity (mm/h). Size is equal to the number of layers.
    real(rk), allocatable :: t_sat(:)     ! volumetric water content (-) at saturation. Size is equal to the number of layers.
    real(rk), allocatable :: t_fc(:)      ! volumetric water content (-) at field capacity. Size is equal to the number of layers.
    real(rk), allocatable :: t_wp(:)      ! volumetric water content (-) at wilting point. Size is equal to the number of layers.
    real(rk), allocatable :: t_res(:)     ! residual volumetric water content (-). Size is equal to the number of layers.
    real(rk), allocatable :: n_brooks(:)  ! fitting parameter for the percolation model. Read in input or calculated at runtime if = *
end type
type(soil_properties_database), allocatable :: soil_db(:) !GLOBAL VARIABLE! example call: ksat = soil_db(soil_id)%ksat(layer_n)

type irrigation_methods_database
    integer :: id                        ! 1=Surface, 2=Sprinkler, 3=Micro, 4=Flood
    logical :: above_canopy              ! If .true., irrigation water can be intercepted by vegetation.
    real(rk) :: fw                       ! fraction of soil surface that is wet during irrigation
    real(rk), dimension(24) :: irr_hours ! fraction of daily irrigation that is delivered each hour of the day
    real(rk) :: trigger                  ! fraction of RAW that needs to be depleted for irrigation to begin
    real(rk) :: eff                      ! estimated ratio between evapotranspirable water and irrigation amount. The lower it is, the more water the model will apply.
                                         !   e.g. to increase soil mositure by 50 mm, if eff=0.8, the model will apply 62.5 mm; actual losses are not affected by this value.
    real(rk) :: h_fixed                  ! amount of water to apply with each event when simulating fixed volume irrigation

end type
type(irrigation_methods_database), allocatable :: irr_db(:) ! GLOBAL VARIABLE! Example call: eff = irr_db(irr_method)%eff

type landuse_properties_database
    integer :: id
    integer, allocatable :: crop_ids(:) ! crops grown in a year in this landuse. mod_cropcoeff uses this information to build crop_ts%id.
    logical :: is_wild                  ! todo: implement?
    logical :: is_urban                 ! todo: implement?
    ! other possible properties include irrigation possibilities (e.g., are there pressurized systems?), drainage systems,
    ! , ... i.e. anything that is 'static' and not related to a specific crop.
    ! While this sort of information could also fit in the "cell_info" type, its tidier to have it here, and avoids too many repetitions.
end type
type(landuse_properties_database), allocatable :: land_db(:) ! GLOBAL VARIABLE! Example call: is_urban = landuse_db(landuse_id)%is_urban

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

type layer_info_for_HSG
    real(rk) :: top_depth
    real(rk) :: k_sat
    real(rk) :: h_w_tab ! (mm; water table's seasonal high)
end type

contains

! Generates the global variables soiL_db, crop_db, land_db and irr_db from input files
subroutine import_databases()
    character(len=32), allocatable :: crop_file_names(:)
    integer :: db_entries

    ! Import soil database
    call import_soil_db(soil_db)
    db_entries = count(soil_db(:)%id > 0)
    print *, "Imported parameters for", itoa(db_entries), "soil profiles"
    call warn_abt_missing_ids(size(soil_db), db_entries, "soil")
    call fill_missing_n_brooks(soil_db)
    call calc_hydr_soil_group(soil_db)

    ! Import landuse database
    call import_landuse_db(land_db, crop_file_names)
    db_entries = count(land_db(:)%id > 0)
    print *, "Imported parameters for", itoa(db_entries), "landuse classes"
    call warn_abt_missing_ids(size(land_db), db_entries, "landuse")

    ! Import crop database
    call import_crop_db(crop_file_names, crop_db)
    db_entries = count(crop_db(:)%id > 0)
    print *, "Imported parameters for", itoa(db_entries), "crops"
    call warn_abt_missing_ids(size(crop_db), db_entries, "crop")

    ! Import irrigation database (if irrigation is needed)
    if (options%sim_mode /= 0) then
        call import_irr_db(irr_db)
        db_entries = count(irr_db(:)%id > 0)
        print *, "Imported parameters for", itoa(db_entries), "irrigation methods"
        call warn_abt_missing_ids(size(irr_db), db_entries, "irrigation methods")
    end if
end subroutine import_databases

! User is warned if entries < size(db_size), unless db_size is too small to matter (verbose mode overrides this restriction)
subroutine warn_abt_missing_ids(db_size, db_entries, name)
    integer, intent(in) :: db_size, db_entries
    character(len=*), intent(in) :: name
    if (db_entries == db_size .or. (db_size < 99 .and. .not. arg%verbose)) return ! --> doesn't warn
    print *, 'Warning - It appears that the ',trim(name),' database contains missing IDs (i.e. not all IDs are consecutive).'
    print *, '          this is not a problem, but might slow the model down if there are many (>100) missing IDs.'
    print *, '          There are', itoa(db_entries), 'actual entries, but memory is allocated for', itoa(db_size), 'entries.'
    print *, "          Consider modifying entries' ids to start from 1 and be consecutive."
end subroutine warn_abt_missing_ids

! Imports soil information from a .txt database. The resulting db is indexed according to soil_id.
! Allows soils in different orders and missing IDs (although the memory for those soils is still allocated)
subroutine import_soil_db(db)
    type(soil_properties_database), allocatable, intent(out) :: db(:)
    integer :: unit, ios, i, num_profiles = 0
    integer, allocatable :: id_list(:), n_layers(:)
    integer :: soil_id, layer, profile_pos, n_tokens
    character(len=512) :: full_path, line
    character(len=32) :: tokens(32)

    full_path = trim(paths%soil_fold)//trim(paths%soil_db)
    call open_input_file(full_path, arg%reckless, unit)

    ! First pass: counts instances and allocates memory
    allocate(id_list(9999), n_layers(9999))
    n_layers(:) = 0
    do
        read(unit, '(A)', iostat=ios) line
        if (ios /= 0) exit
        call split_into_tokens(line, tokens, n_tokens)
        read(tokens(1), *) soil_id

        profile_pos = findloc(id_list(1:num_profiles), soil_id, dim=1)
        if (profile_pos == 0) then         ! New profile found
            num_profiles = num_profiles + 1
            id_list(num_profiles) = soil_id
            n_layers(num_profiles) = 1
        else
            n_layers(profile_pos) = n_layers(profile_pos) + 1
        end if
    end do
    allocate(db(num_profiles))
    db(:)%id = 0 ! Initialize all ids as 0 so that only actual entries have id /= 0
    do i = 1, num_profiles
        db(i)%num_layers = n_layers(i)
        allocate(db(i)%thickness(n_layers(i)))
        allocate(db(i)%k_sat(n_layers(i)))
        allocate(db(i)%t_sat(n_layers(i)))
        allocate(db(i)%t_fc(n_layers(i)))
        allocate(db(i)%t_wp(n_layers(i)))
        allocate(db(i)%t_res(n_layers(i)))
        allocate(db(i)%n_brooks(n_layers(i)))
    end do

    rewind(unit) ! Second pass: stores data
    read(unit, *); read(unit, *) ! Skips comment and header

    do
        read(unit, '(A)', iostat=ios) line
        if (ios /= 0) exit
        call split_into_tokens(line, tokens, n_tokens)
        call assign_token(tokens(1), soil_id); db(soil_id)%id = soil_id
        call assign_token(tokens(2), layer)
        call assign_token(tokens(3), db(soil_id)%thickness(layer))
        call assign_token(tokens(4), db(soil_id)%k_sat(layer))
        call assign_token(tokens(5), db(soil_id)%t_sat(layer))
        call assign_token(tokens(6), db(soil_id)%t_fc(layer))
        call assign_token(tokens(7), db(soil_id)%t_wp(layer))
        call assign_token(tokens(8), db(soil_id)%t_res(layer))
        call assign_token(tokens(9), db(soil_id)%n_brooks(layer))
    end do
    close(unit)
end subroutine import_soil_db

subroutine import_landuse_db(db, crop_file_names)
    type(landuse_properties_database), allocatable, intent(out) :: db(:)
    character(len=32), allocatable, intent(out) :: crop_file_names(:)

    character(len=512) :: full_path, line
    character(len=32) :: tokens(20)
    character(len=256), allocatable :: temp_crop_files(:)
    integer :: unit, ios, id, max_id, nfields
    integer :: i, j, p, nfiles, file_num, n_crops, found
    logical :: is_urb, is_wild

    full_path = trim(paths%land_fold)//trim(paths%land_db)
    call open_input_file(full_path, arg%reckless, unit)

    ! First pass: determine max ID and collect unique crop file names
    max_id = 0
    nfiles = 0
    allocate(temp_crop_files(99))

    do
        read(unit, '(A)', iostat=ios) line
        if (ios /= 0) exit
        call split_into_tokens(line, tokens, nfields)

        call assign_token(tokens(1), id)
        if (id > max_id) max_id = id

        do j = 4, nfields
            if (trim(tokens(j)) /= '*' .and. len_trim(tokens(j)) > 0) then
                found = findloc(temp_crop_files(1:nfiles), trim(tokens(j)), dim=1)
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
    db(:)%id = 0

    ! Second pass: assign values
    rewind(unit)
    read(unit, *); read(unit, *) ! skip comment and header

    do
        read(unit, '(A)', iostat=ios) line
        if (ios /= 0) exit
        call split_into_tokens(line, tokens, nfields)

        call assign_token(tokens(1), id)
        if (id < 0 .or. id > max_id) cycle

        call assign_token(tokens(2), is_urb)
        call assign_token(tokens(3), is_wild)

        ! Count valid crops
        n_crops = count([(trim(tokens(j)) /= '*' .and. len_trim(tokens(j)) > 0, j = 4, nfields)])

        if (allocated(db(id)%crop_ids)) deallocate(db(id)%crop_ids)
        allocate(db(id)%crop_ids(n_crops))

        n_crops = 0
        do j = 4, nfields
            if (trim(tokens(j)) /= '*' .and. len_trim(tokens(j)) > 0) then
                n_crops = n_crops + 1

                found = findloc(crop_file_names, trim(tokens(j)), dim=1)
                if (found /= 0) then
                    p = scan(crop_file_names(found), '_')
                    if (p > 1) then
                        read(crop_file_names(found)(:p-1), *, iostat=ios) file_num
                        if (ios == 0) then
                            db(id)%crop_ids(n_crops) = file_num
                        else
                            db(id)%crop_ids(n_crops) = -1 ! fallback for parsing error
                        end if
                    else ! "_" not found in filename
                        print *, "Unexpected crop file. Make sure that all crop files start with x_, where x is crop number."
                        print *, "Also check crop references in the landuse database - they should match the crop filename."
                        call pause_and_stop
                    end if
                end if
            end if
        end do
        db(id)%id       = id
        db(id)%is_urban = is_urb
        db(id)%is_wild  = is_wild
    end do
    close(unit)
end subroutine import_landuse_db

! acts as a link between import_databases and read_crop_par (which is mostly unaltered from cropcoeff v4)
subroutine import_crop_db(crop_file_names, db)
    character(len=32), allocatable, intent(inout) :: crop_file_names(:)
    type(crop_properties_database), allocatable, intent(out) :: db(:)
    character(len=256) :: folder
    character(len=64) :: filename
    character(len=512) :: filepath
    integer :: i, id, ios, max_id, split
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
        split = scan(filename, '_')
        if (split > 1) then
            read(filename(:split-1), *, iostat=ios) id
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
        split = scan(filename, '_')
        if (split > 1) then
            read(filename(:split-1), *, iostat=ios) id
            if (ios /= 0) then
                print *, 'Error reading crop parameter file: ', trim(filepath)
            else if (id >= 0 .and. id <= max_id) then
                filepath = trim(folder)//filename
                call read_crop_file(filepath, db(id))
                db(id)%id = id
                db(id)%file_name = filename
                ! Optionally, extract crop name from filename (without id and extension)
                if (len_trim(filename) > split+4) then
                    db(id)%name = filename(split+1:len_trim(filename)-4)
                else
                    db(id)%name = filename(split+1:)
                end if
            end if
        else
            print *, 'Filename does not start with a number: ', trim(filename)
        end if
    end do
end subroutine import_crop_db

subroutine import_irr_db(db)
    type(irrigation_methods_database), allocatable, intent(out) :: db(:)
    character(len=256) :: full_path, filename, method_path
    character(len=256), allocatable :: filelist(:)
    integer :: unit, ios, n_methods, i, idx, max_id, p
    logical :: in_list
    character(len=512) :: line
    character(len=256) :: val, comment
    character(len=32) :: label

    full_path = trim(paths%irr_fold) // trim(paths%irr_methods_list)
    open(newunit=unit, file=full_path, status='old', action='read', iostat=ios)
    if (ios /= 0) then
        print *, "Error opening irrigation methods master file: ", trim(full_path)
        call pause_and_stop
    end if

    ! Reads the names of irrigation method files and stores them in filelist()
    in_list = .false.
    n_methods = 0
    allocate(filelist(99)) ! assume max 99 methods
    do
        read(unit, '(A)', iostat=ios) line
        if (ios /= 0) exit
        call parse_input_line(line, label, val, comment)
        if (label == '' .or. label == paths%irr_methods_list) cycle
        if (index(lower_case(label), 'list') > 0) then
            in_list = .true.
            cycle
        end if
        if (in_list) then
            if (index(lower_case(label), 'endlist') > 0) exit
            n_methods = n_methods + 1
            filelist(n_methods) = label
        end if
    end do
    close(unit)
    if (n_methods == 0) then
        print *, "No irrigation method files found in master file."
        call pause_and_stop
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
        call pause_and_stop
    end if

    allocate(db(max_id))
    db(:)%id = 0 ! Initialize all ids as 0 so that only actual entries have id /= 0
    ! Reads each irrigation method file
    do i = 1, n_methods
        filename = trim(filelist(i))
        if (filename == paths%irr_methods_list) cycle ! skips the list file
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

    character(len=512) :: line
    character(len=256) :: val, comment
    character(len=32) :: label
    integer :: unit, ios, is_hour, hour, line_n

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

    do
        read(unit, '(A)', iostat=ios) line
        if (ios /= 0) exit
        line_n = line_n + 1

        call parse_input_line(line, label, val, comment)
        if (label == '') cycle

        ! If label can be read as an integer (i.e. iostat=0),
        ! , it's assumed to represent an hour in irrigation run time
        read (label, *, iostat=is_hour) hour
        if (is_hour == 0 .and. hour >= 1 .and. hour <= 24) then ! todo: make sure that iostat =/ 0 doesn't cause issues
            read (val, *, iostat=is_hour) irr%irr_hours(hour)
            cycle
        end if

        select case (label)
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

! Reads from the file "cropname.tab" info to initialize an element of the array "crops" (from cropcoeffv4; former read_crop_par)
subroutine read_crop_file(parFilePath, crop)
    character(len=*), intent(in) :: parFilePath
    type(crop_properties_database), intent(inout) :: crop

    integer :: i, unit, ios, ie ! To iter and check for errors
    character(len=512) :: line
    character(len=256) :: val, comment
    character(len=32) :: label
    integer :: ncols, line_n = 0, p, dummy_size

    ncols = -1
    dummy_size = 100

    open (file=trim(parFilePath), newunit=unit, status='old', action="read", iostat=ios)
    if (ios /= 0) then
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
        read (unit, '(A)', iostat=ios) line
        if (ios == 0) then
            line_n = line_n + 1

            call parse_input_line(line, label, val, comment)
            if (label == '') cycle

            ! check end of table
            if  (label == 'endtable') then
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
                        write (val, "(I2)") line_n
                    CASE DEFAULT
                        print *, "WARNING: Unrecognized variable in crop file", parFilePath,": ",label
                end select
            elseif (ncols == 5) then
                !print *,'read row 5',trim(label)
                val = trim(replace_str(label,'*',trim(ftoa(no_value))))
                read(val,*,iostat=ie) crop%gdd_prog(i), crop%kcb_prog(i), crop%lai_prog(i), &
                                    & crop%height_prog(i), crop%root_z_prog(i)
                crop%cn_prog(i) = no_value
                crop%fc_prog(i) = no_value
                crop%r_stress(i) = 0.0
                crop%ky_prog(i) = no_value
                i=i+1
            ELSEif (ncols == 6) then
                !print *,'read row 6'
                val = trim(replace_str(label,'*',trim(ftoa(no_value))))
                read(val,*) crop%gdd_prog(i), crop%kcb_prog(i), crop%lai_prog(i), crop%height_prog(i), &
                          & crop%root_z_prog(i),crop%cn_prog(i)
                crop%fc_prog(i) = no_value
                crop%r_stress(i) = 0.0
                crop%ky_prog(i) = no_value
                i=i+1
            ELSEif (ncols == 7) then
                !print *,'read row 7'
                val = trim(replace_str(label,'*',trim(ftoa(no_value))))
                read(val,*) crop%gdd_prog(i), crop%kcb_prog(i), crop%lai_prog(i), crop%height_prog(i), &
                          & crop%root_z_prog(i),crop%cn_prog(i),crop%fc_prog(i)
                crop%r_stress(i) = 0.0
                crop%ky_prog(i) = no_value
                i=i+1
            ELSEif (ncols == 8) then
                !print *,'read row 8'
                val = trim(replace_str(label,'*',trim(ftoa(no_value))))
                read(val,*) crop%gdd_prog(i), crop%kcb_prog(i), crop%lai_prog(i), crop%height_prog(i), &
                          &crop%root_z_prog(i), crop%cn_prog(i), crop%fc_prog(i), crop%r_stress(i)
                crop%ky_prog(i) = no_value
                i=i+1
            ELSEif (ncols == 9) then
                !print *,'read row 9'
                val = trim(replace_str(label,'*',trim(ftoa(no_value))))
                read(val,*) crop%gdd_prog(i), crop%kcb_prog(i), crop%lai_prog(i), crop%height_prog(i), &
                          & crop%root_z_prog(i), crop%cn_prog(i), crop%fc_prog(i), crop%r_stress(i), crop%ky_prog(i)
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

end subroutine read_crop_file

subroutine fill_missing_n_brooks(db)
    type(soil_properties_database), intent(inout) :: db(:)
    real(rk) :: k_sat, t_sat, t_fc, t_res
    integer :: p, l, x = 0, tot = 0
    !if (any(soil_db%n_brooks(:) == no_value, dim=1))  todo decide whether to add a check or run the loops anyway (consider how db(:)%n_brooks(:) can't be computed)
    do p = 1, size(db)
        if (db(p)%id == 0) cycle ! Empty entry (remember that size(db) can be higher than the actual number of profiles)
        do l = 1, db(p)%num_layers
            tot = tot + 1
            if (db(p)%n_brooks(l) /= no_value) cycle
            k_sat = db(p)%k_sat(l)
            t_sat = db(p)%t_sat(l)
            t_fc =  db(p)%t_fc(l)
            t_res = db(p)%t_res(l)
            db(p)%n_brooks(l) = log(0.2_rk / (10._rk * 24._rk * k_sat)) / log( (t_fc - t_res) / (t_sat - t_res))
            x = x + 1
        end do
    end do
    if (arg%verbose) then
        print *, ''
        print *, 'out of the total', itoa(tot), 'Brooks "N" percolation parameters needed (== total number of soil layers),'
        print *, itoa(tot-x), 'were read in input, while', itoa(x), 'were calculated by the model (due to missing input data).'
    end if
end subroutine fill_missing_n_brooks

subroutine calc_hydr_soil_group(db)
    type(soil_properties_database), intent(inout) :: db(:)
    real(rk), parameter :: min_val = 0.01 ! beware the units! This is 0.01 μm/s
    real(rk), parameter :: u = 3600._rk/1000._rk ! Unit conversion to mm/h (i.e. actual_min_val = min_val*u)
    real(rk) :: cum_depth, imp_depth, h_w_tab, max_d, min_ksat, thr_1=0, thr_2=0, thr_3=0
    type(layer_info_for_HSG), allocatable :: lyr_data(:)
    integer :: p, l, imp_lyr, min_lyr, n_layers

    do p = 1, size(db)
        if (db(p)%id == 0) cycle ! Skips any empty entry (remember that size(db) can be higher than the actual number of profiles)

        ! Fills the lyr_data array
        n_layers = db(p)%num_layers
        allocate(lyr_data(0:n_layers))
        lyr_data(0)%top_depth = huge(0._rk); lyr_data(0)%k_sat = 0
        lyr_data(:)%h_w_tab = no_value ! todo: actually pass the water table values, then chose how to deal with dual SHG values for wet soils
        cum_depth = 0
        do l = 1, n_layers
            lyr_data(l)%top_depth = cum_depth
            lyr_data(l)%k_sat = db(p)%k_sat(l)
            cum_depth = cum_depth + db(p)%thickness(l)
        end do

        ! Finds the uppermost impermeable layer (i.e. first layer where k_sat < min_val)
        imp_lyr = 0
        do l = 1, n_layers
            if (lyr_data(l)%k_sat < min_val*u) then
                imp_lyr = l
                exit
            end if
        end do

        ! Finds the least-permeable layer (not necessarily == imp_lyr)
        min_lyr = minloc(lyr_data(1:)%k_sat, dim=1)

        imp_depth = lyr_data(imp_lyr)%top_depth
        h_w_tab = merge(huge(0._rk), lyr_data(imp_lyr)%h_w_tab, lyr_data(imp_lyr)%h_w_tab == no_value)

        if (imp_depth < 500._rk)                                   then
            db(p)%cn_group = 4 ! class "D"
            deallocate(lyr_data)
            cycle
        else if (imp_depth >= 500._rk .and. imp_depth <= 1000._rk) then
            if (h_w_tab < 600._rk)       then
                max_d = 600._rk
                thr_1 = 40._rk*u; thr_2 = 10._rk*u; thr_3 = 1._rk*u
            else if (h_w_tab >= 600._rk) then
                max_d = 500._rk
                thr_1 = 40._rk*u; thr_2 = 10._rk*u; thr_3 = 1._rk*u
            end if
        else if (imp_depth > 1000._rk)                             then ! this is the case also if min_lyr = 0 (due to imp_depth = huge)
            if (h_w_tab < 600._rk)                             then
                max_d = 1000._rk
                thr_1 = 10._rk*u; thr_2 = 4._rk*u; thr_3 = 0.4_rk*u
            else if (h_w_tab>=600._rk .and. h_w_tab<=1000._rk) then
                max_d = 500._rk
                thr_1 = 40._rk*u; thr_2 = 10._rk*u; thr_3 = 1._rk*u
            else if (h_w_tab > 1000._rk)                       then
                max_d = 1000._rk
                thr_1 = 10._rk*u; thr_2 = 4._rk*u; thr_3 = 0.4_rk*u
            end if
        end if

        min_ksat = min_ksat_within_depth(lyr_data, max_d)
        if (min_ksat >  thr_1)                        db(p)%cn_group = 1 ! class "A"
        if (min_ksat <= thr_1 .and. min_ksat > thr_2) db(p)%cn_group = 2 ! class "B"
        if (min_ksat <= thr_2 .and. min_ksat > thr_3) db(p)%cn_group = 3 ! class "C"
        if (min_ksat <= thr_3)                        db(p)%cn_group = 4 ! class "D"

        print *, "Soil profile", db(p)%id, "has CN group", db(p)%cn_group, "with minimum k_sat of", min_ksat, "mm/h"
        deallocate(lyr_data)
    end do
end subroutine

pure function min_ksat_within_depth(lyr_data, max_depth) result(min_k_sat)
    type(layer_info_for_HSG), intent(in) :: lyr_data(:)
    real(rk), intent(in) :: max_depth
    real(rk) :: min_k_sat
    integer :: i
    min_k_sat = huge(0._rk) ! Initialize to a large value

    do i = 1, size(lyr_data)
        if (lyr_data(i)%top_depth <= max_depth) then
            if (i == 1) then
                min_k_sat = lyr_data(i)%k_sat
            else
                min_k_sat = min(min_k_sat, lyr_data(i)%k_sat)
            end if
        end if
    end do
end function
end module mod_databases