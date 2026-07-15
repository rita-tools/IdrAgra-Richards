module mod_databases
use mod_utility, only: no_value, rk, resize_1d_array, fillMissingK, fillMissingL, itop, ftop, &
                     & replace_char, replace_str, remove_rep_char, lower_case, split_into_tokens, &
                     & parse_input_line, pause_and_stop, open_input_file, assign_value, ftoa, no_value_i, positive
use mod_logger, only: loge, logw, logi
use mod_spacetime, only: date_type
use mod_settings, only: paths, opts, arg, pars
implicit none
private
public :: soil_db, crop_db, irr_db, land_db, read_crop_file, crop_properties_database, import_databases, &
          & soil_properties_database, fill_missing_soil_params, van_genuchten_params, &
          & vg_smoothing_cache, soil_profile_geometry

! All database entries are ordered so that their id is the same as their position in the array
! This makes looking up parameters effortless.

type van_genuchten_params
    real(rk) :: n
    real(rk) :: m
    real(rk) :: a ! alpha
end type
type vg_smoothing_cache
    real(rk) :: t_smooth_start = 0._rk
    real(rk) :: dt_dpsi_smooth_start = 0._rk
end type
type soil_profile_geometry
    real(rk), allocatable :: bot_mm(:)
    real(rk), allocatable :: z_mid(:)
end type
type soil_properties_database
    integer :: id
    integer :: num_layers                            ! number of layers in the profile.
    integer :: cn_group                              ! used in CN table. A=1, B=2, C=3, D=4.
    real(rk) :: tew = 0._rk                         ! total evaporable water in the first layer (mm)
    real(rk) :: rew = 0._rk                         ! readily evaporable water in the first layer (mm)
    real(rk), allocatable :: thickness(:)            ! thickness of the layer (mm).
    real(rk), allocatable :: k_sat(:)                ! saturated hydraulic conductivity (mm/h).
    real(rk), allocatable :: t_sat(:)                ! volumetric water content (-) at saturation.
    real(rk), allocatable :: t_fc(:)                 ! volumetric water content (-) at field capacity.
    real(rk), allocatable :: t_wp(:)                 ! volumetric water content (-) at wilting point.
    real(rk), allocatable :: t_res(:)                ! residual volumetric water content (-).
    type(van_genuchten_params), allocatable :: vg(:) ! van Genuchten retention curve parameters.
    type(vg_smoothing_cache), allocatable :: vg_smooth(:)! cached constants for vg smoothing near saturation (it'd be clearer to build them in-place, but this is faster)
    type(soil_profile_geometry) :: geom              ! cached static layer geometry for the Richards solver
end type

type(soil_properties_database), allocatable :: soil_db(:) !GLOBAL VARIABLE! example call: ksat = soil_db(soil_id)%ksat(layer_n)

type irrigation_methods_database
    integer :: id = 0                           ! 1=Surface, 2=Sprinkler, 3=Micro, 4=Flood
    logical :: above_canopy = .false.           ! If .true., irrigation water can be intercepted by vegetation.
    real(rk) :: fw = 1._rk                      ! fraction of soil surface that is wet during irrigation
    real(rk), dimension(24) :: irr_hours = 0._rk! fraction of daily irrigation that is delivered each hour of the day
    real(rk) :: trigger = 0.5_rk                ! fraction of RAW that needs to be depleted for irrigation to begin
    real(rk) :: h_fixed = 0._rk                 ! amount of water to apply with each event when simulating fixed volume irrigation
    real(rk) :: h_pond_max = no_value           ! pond drainage threshold. Overrides pars%h_pond_max if /= no_value.
    real(rk) :: loss_a = 0._rk                  ! irrigation losses model: loss_pct = a + b * wind + c * temp_avg
    real(rk) :: loss_b = 0._rk
    real(rk) :: loss_c = 0._rk

end type
type(irrigation_methods_database), allocatable :: irr_db(:) ! GLOBAL VARIABLE! Example call: eff = irr_db(irr_method)%eff

type landuse_properties_database
    integer :: id
    integer, allocatable :: crop_ids(:) ! crops grown in a year in this landuse.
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
    logical :: kc_b_needs_adj! If .true., kcb values will undergo FAO's correction (they are not valid for the simulation's climate)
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

    logical :: does_vern        ! if .true., the crop responds to vernalization (making following parameters relevant)
    real(rk) :: vern_min_temp
    real(rk) :: vern_max_temp
    real(rk) :: vern_fact_start
    integer :: vern_start_days
    integer :: vern_end_days
    real(rk) :: vern_slope

    integer :: photo_class    ! impact of photoperiod [0=Day-neutral plants, 1=Long-day plants, 2=Short-day plants]
    real(rk) :: photo_min_hrs ! day length threshold below (above) which no accumulation of physiological time occurs for long-day (short-day) crops
    real(rk) :: photo_max_hrs ! day length threshold above (below) which maximum accumulation of physiological time occurs for long-day (short-day) crops

    real(rk) :: wat_prod           ! water productivity (kg/m3)
    real(rk) :: k_sink             ! crop sink strength coefficient
    real(rk) :: temp_crit          ! critical temperature threshold for heat stress [°C]
    real(rk) :: temp_lim           ! limit temperature threshold for heat stress[°C]
    real(rk) :: hi                 ! harvest index
    real(rk) :: kyt                ! water stress coefficient overall
    real(rk) :: ky1, ky2, ky3, ky4 ! water stress coefficients at ini, dev, mid, end stages

    ! Todo: make it so that all _prog variables have the same size and correctly fill missing (*) values (interpolate them)
    real(rk), allocatable :: gdd_prog(:)    ! GDD thresholds used to simulate lai, kcb, height and root depth progression.
    real(rk), allocatable :: lai_prog(:)    ! lai values (m/m) at each GDD threshold
    real(rk), allocatable :: kc_b_prog(:)    ! kcb values at each GDD threshold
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
    call logi("Imported parameters for"//itop(db_entries)//"soil profiles")
    call warn_abt_missing_ids(size(soil_db), db_entries, "soil")
    call fill_missing_soil_params(soil_db)
    call initialize_soil_geometry_cache(soil_db)
    call initialize_vg_smooth_cache(soil_db)
    call calc_hydr_soil_group(soil_db)
    ! todo: add a function that warns the user if the max storage of one of the layers is lower than the k_sat of another layer. This could lead to unrealistic percolation rates.

    ! Import landuse database
    call import_landuse_db(land_db, crop_file_names)
    db_entries = count(land_db(:)%id > 0)
    call logi("Imported parameters for"//itop(db_entries)//"landuse classes")
    call warn_abt_missing_ids(size(land_db)-1, db_entries, "landuse") ! -1 because landuse_db is 0-based with 0 being added by the model (not user)

    ! Import crop database
    call import_crop_db(crop_file_names, crop_db)
    db_entries = count(crop_db(:)%id > 0)
    call logi("Imported parameters for"//itop(db_entries)//"crops")
    call warn_abt_low_kc_b()
    call warn_abt_missing_ids(size(crop_db), db_entries, "crop")
    if (.not. crop_db(0)%is_irrig) call logw("Due to 0_empty_crop.tab having Irrigation = 0, decision tables for irrigation"//&
                                            &" won't be able to trigger irrigation outside a crop's growing period.")

    ! Import irrigation database (if irrigation is needed)
    if (opts%sim_mode /= 0) then
        call import_irr_db(irr_db)
        db_entries = count(irr_db(:)%id > 0)
        call logi("Imported parameters for"//itop(db_entries)//"irrigation methods")
        call warn_abt_missing_ids(size(irr_db), db_entries, "irrigation methods")
    else
        allocate(irr_db(0:0)) ! Safeguard; together with default db parameters this keeps the simulation safe in mode 0 even if it encounters irr_db checks
    end if
end subroutine import_databases

subroutine warn_abt_low_kc_b()
    integer :: i
    do i = 1, size(crop_db) - 1
        if (allocated(crop_db(i)%kc_b_prog)) then
            if (any(crop_db(i)%kc_b_prog(:) < pars%kc_min)) then
                call logw('In the developement table of crop "'//trim(crop_db(i)%name)//'" there are some &
                         &kc_b values below kc_min ('//ftoa(pars%kc_min)//'; see the parameters file). &
                         &Whenever this would lead to kc_b < kc_min, kc_min will be used instead.')
            end if
        end if
    end do
end subroutine warn_abt_low_kc_b

! User is warned if entries < size(db_size), unless db_size is too small to matter (verbose mode overrides this restriction)
subroutine warn_abt_missing_ids(db_size, db_entries, name)
    integer, intent(in) :: db_size, db_entries
    character(len=*), intent(in) :: name
    if (db_entries == db_size .or. (db_size < 99 .and. .not. arg%verbose)) return ! --> doesn't warn
    call logw("It appears that the "//trim(name)//" database contains missing IDs (i.e. not all IDs are consecutive). &
             &this is not a problem, but might slow the model down if there are many (>100) missing IDs. &
             &There are"//itop(db_entries)//"actual entries, but memory is allocated for"//itop(db_size)//"entries. &
             &Consider modifying entries' ids to start from 1 and be consecutive.")
end subroutine warn_abt_missing_ids

! Imports soil information from a .txt database. The resulting db is indexed according to soil_id.
! Allows soils in different orders and missing IDs (although the memory for those soils is still allocated)
subroutine import_soil_db(db)
    type(soil_properties_database), allocatable, intent(out) :: db(:)
    integer :: unit, ios, i, num_profiles = 0, max_id = 0
    integer, allocatable :: id_list(:), n_layers(:)
    integer :: soil_id, layer, n_tokens
    character(len=512) :: full_path, line
    character(len=32) :: tokens(17)

    full_path = trim(paths%soil_fold)//trim(paths%soil_db)
    call open_input_file(full_path, arg%reckless, unit)

    ! First pass: counts instances and allocates memory
    allocate(id_list(9999), n_layers(9999))
    id_list(:) = 0
    n_layers(:) = 0
    do
        read(unit, '(A)', iostat=ios) line
        if (ios /= 0) exit
        call split_into_tokens(line, tokens, n_tokens)
        if (n_tokens == 0) cycle
        read(tokens(1), *) soil_id

        if (id_list(soil_id) == 0) then
            ! New profile found (by soil_id)
            num_profiles = num_profiles + 1
            id_list(soil_id) = soil_id
            n_layers(soil_id) = 1
            if (soil_id > max_id) max_id = soil_id
        else
            ! Existing profile: increment its layer count
            n_layers(soil_id) = n_layers(soil_id) + 1
        end if
    end do

    allocate(db(max_id))
    db(:)%id = 0 ! Initialize all ids as 0 so that only actual entries have id /= 0
    do i = 1, max_id
        if (id_list(i) /= 0) then
            db(i)%num_layers = n_layers(i)
            allocate(db(i)%thickness(n_layers(i)))
            allocate(db(i)%k_sat(n_layers(i)))
            allocate(db(i)%t_sat(n_layers(i)))
            allocate(db(i)%t_fc(n_layers(i)))
            allocate(db(i)%t_wp(n_layers(i)))
            allocate(db(i)%t_res(n_layers(i)))
            allocate(db(i)%vg(n_layers(i)))
        end if
    end do

    rewind(unit) ! Second pass: stores data
    read(unit, *); read(unit, *) ! Skips comment and header

    do
        read(unit, '(A)', iostat=ios) line
        if (ios /= 0) exit
        call split_into_tokens(line, tokens, n_tokens)
        if (n_tokens == 0) cycle
        call assign_value(tokens(1), soil_id); db(soil_id)%id = soil_id
        call assign_value(tokens(2), layer)
        call assign_value(tokens(3), db(soil_id)%thickness(layer))
        call assign_value(tokens(4), db(soil_id)%k_sat(layer))
        call assign_value(tokens(5), db(soil_id)%t_sat(layer))
        call assign_value(tokens(6), db(soil_id)%t_fc(layer))
        call assign_value(tokens(7), db(soil_id)%t_wp(layer))
        call assign_value(tokens(8), db(soil_id)%t_res(layer))
        call assign_value(tokens(9), db(soil_id)%vg(layer)%n)
        call assign_value(tokens(10), db(soil_id)%vg(layer)%m)
        call assign_value(tokens(11), db(soil_id)%vg(layer)%a)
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
    logical :: is_urb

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

        call assign_value(tokens(1), id)
        if (id > max_id) max_id = id

        do j = 3, nfields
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

        call assign_value(tokens(1), id)
        if (id < 0 .or. id > max_id) cycle

        call assign_value(tokens(2), is_urb)

        ! Count valid crops
        n_crops = count([(trim(tokens(j)) /= '*' .and. len_trim(tokens(j)) > 0, j = 3, nfields)])

        if (allocated(db(id)%crop_ids)) deallocate(db(id)%crop_ids)
        allocate(db(id)%crop_ids(n_crops))

        n_crops = 0
        do j = 3, nfields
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
                        call loge("Unexpected crop file. Make sure that all crop files start with x_, where x is crop number. &
                                 &Also check crop references in the landuse database - they should match the crop filename.")
                        call pause_and_stop
                    end if
                end if
            end if
        end do
        db(id)%id       = id
        db(id)%is_urban = is_urb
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
        call logw("No valid crop files found in crop_file_names.")
        allocate(db(0:-1))
        return
    end if

    allocate(db(0:max_id))
    db(:)%id = 0 ! Initialize all ids as 0 so that only actual entries have id /= 0

    ! Read each crop file and fill db(id)
    do i = 1, size(crop_file_names)
        filename = trim(crop_file_names(i))
        split = scan(filename, '_')
        if (split > 1) then
            read(filename(:split-1), *, iostat=ios) id
            if (ios /= 0) then
                call loge('Could not read crop parameter file: '//trim(filepath))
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
            call loge('Filename does not start with a number: '//trim(filename))
        end if
    end do

    ! Ensure each CN class value is within the expected range (1-9)
    do i = 0, max_id
        if (db(i)%id /= 0 .and. (db(i)%cn_class < 1 .or. db(i)%cn_class > 9)) then
            call logw('Crop ID '//itop(i)//' has an invalid CN class value: '//itop(db(i)%cn_class)//&
                    &'. It should be between 1 and 9. It will be set to 1 (bare soil) for this simulation.')
            db(i)%cn_class = 1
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

    full_path = trim(paths%irr_methods_fold) // trim(paths%irr_methods_list)
    open(newunit=unit, file=full_path, status='old', action='read', iostat=ios)
    if (ios /= 0) then
        call loge("Couldn't open irrigation methods list file: "//trim(full_path))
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
        call logw("No irrigation method files found in the irrigation methods list file.")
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
        call logw("No valid irrigation method IDs found in the irrigation methods list file.")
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
                method_path = trim(paths%irr_methods_fold) // filename
                call read_irr_method_file(method_path, db(idx))
                db(idx)%id = idx
            else
                call loge("Invalid irrigation method file name: "//trim(filename))
            end if
        else
            call loge("Irrigation method file name does not start with a number: "//trim(filename))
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

    line_n = 0
    irr%irr_hours = 0.0
    irr%above_canopy = .false.
    irr%fw = 1.0
    irr%trigger = 0.5
    irr%h_fixed = 0.0
    irr%loss_a = 0.0
    irr%loss_b = 0.0
    irr%loss_c = 0.0

    open(newunit=unit, file=filename, status='old', action='read', iostat=ios)
    if (ios /= 0) then
        call loge("Couldn't open irrigation method file: "//trim(filename))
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
        if (is_hour == 0 .and. hour >= 1 .and. hour <= 24) then
            read (val, *, iostat=is_hour) irr%irr_hours(hour)
            cycle
        end if

        select case (label)
            case('id')
                call assign_value(val, irr%id)
            case('fw')
                call assign_value(val, irr%fw)
            case('k_stress')
                call assign_value(val, irr%trigger)
            case('qadaq')
                call assign_value(val, irr%h_fixed)
            case('a')
                call assign_value(val, irr%loss_a)
            case('b')
                call assign_value(val, irr%loss_b)
            case('c')
                call assign_value(val, irr%loss_c)
            case('interceptionflag')
                if (index(val, 'T') > 0 .or. index(val, 't') > 0) then
                    irr%above_canopy = .true.
                else
                    irr%above_canopy = .false.
                end if
            case('h_pond_max')
                call assign_value(val, irr%h_pond_max)
            case default
                call logw("Unrecognized variable in irrigation method file "//trim(filename)//": "//trim(label))
        end select
    end do
    close(unit)
end subroutine read_irr_method_file

! Reads from the file "cropname.tab" info to initialize an element of the array "crops" (edited from cropcoeffv4; former read_crop_par)
subroutine read_crop_file(parFilePath, crop)
    character(len=*), intent(in) :: parFilePath
    type(crop_properties_database), intent(inout) :: crop

    integer :: i, unit, ios
    character(len=512) :: line
    character(len=256) :: val, comment
    character(len=32) :: label
    integer :: ncols, line_n = 0, p, dummy_size

    ncols = -1
    dummy_size = 100

    open (file=trim(parFilePath), newunit=unit, status='old', action="read", iostat=ios)
    if (ios /= 0) then
        call logw("Couldn't open file"//parFilePath//". Verify that the file exists and is readable. &
                 &Note that the file names in crop folder should match the ones in the landuse database.")
    end if

    p = scan(parFilePath, '/',.true.)
    crop%name = parFilePath(p+1:)
    p = scan(crop%name, '.',.true.)
    crop%name = crop%name(1:p-1)
    crop%file_name = parFilePath

    allocate(crop%gdd_prog(dummy_size), crop%kc_b_prog(dummy_size), crop%lai_prog(dummy_size), crop%height_prog(dummy_size) &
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
            if (label == 'endtable') then
                ! stop reading table
                ncols=-1
            end if

            if (ncols==-1) then
                select case (label)
                    case('sowingdate_min')
                        call assign_value(val, crop%sow_date_min)
                    case('sowingdelay_max')
                        call assign_value(val, crop%sow_delay_max)
                    case('harvestdate_max')
                        call assign_value(val, crop%harv_date_max)
                    case('harvnum_max')
                        call assign_value(val, crop%harv_n_max)
                    case('cropsoverlap')
                        call assign_value(val, crop%crops_overlap)
                    case('tsowing')
                        call assign_value(val, crop%sow_temp)
                    case('tdaybase')
                        call assign_value(val, crop%temp_base)
                    case('tcutoff')
                        call assign_value(val, crop%temp_cutoff)
                    case('vern')
                        call assign_value(val, crop%does_vern)
                    case('tv_min')
                        call assign_value(val, crop%vern_min_temp)
                    case('tv_max')
                        call assign_value(val, crop%vern_max_temp)
                    case('vfmin')
                        call assign_value(val, crop%vern_fact_start)
                    case('vstart')
                        call assign_value(val, crop%vern_start_days)
                    case('vend')
                        call assign_value(val, crop%vern_end_days)
                    case('vslope')
                        call assign_value(val, crop%vern_slope)
                    case('ph_r')
                        call assign_value(val, crop%photo_class)
                    case('daylength_if')
                        call assign_value(val, crop%photo_min_hrs)
                    case('daylength_ins')
                        call assign_value(val, crop%photo_max_hrs)
                    case('wp')
                        call assign_value(val, crop%wat_prod)
                    case('fsink')
                        call assign_value(val, crop%k_sink)
                    case('tcrit_hs')
                        call assign_value(val, crop%temp_crit)
                    case('tlim_hs')
                        call assign_value(val, crop%temp_lim)
                    case('hi')
                        call assign_value(val, crop%hi)
                    case('kyt')
                        call assign_value(val, crop%kyT)
                    case('ky1')
                        call assign_value(val, crop%ky1)
                    case('ky2')
                        call assign_value(val, crop%ky2)
                    case('ky3')
                        call assign_value(val, crop%ky3)
                    case('ky4')
                        call assign_value(val, crop%ky4)
                    case('praw')
                        call assign_value(val, crop%p_raw)
                    case('ainterception')
                        call assign_value(val, crop%a_intercept)
                    case('cl_cn')
                        call assign_value(val, crop%cn_class)
                    case('irrigation')
                        call assign_value(val, crop%is_irrig)
                    case('adj_flag')
                        call assign_value(val, crop%kc_b_needs_adj)
                    case('root_distrib')
                        call assign_value(val, crop%root_distrib)

                    ! Starts reading a table with "ncols" number of columns
                    case('gdd kcb lai hc sr')
                        ncols = 5; i = 1
                    case('gdd kcb lai hc sr cn')
                        ncols = 6; i = 1
                    case('gdd kcb lai hc sr cn fc')
                        ncols = 7; i = 1
                    case('gdd kcb lai hc sr cn fc r_stress')
                        ncols = 8; i = 1
                    case('gdd kcb lai hc sr cn fc r_stress ky')
                        ncols = 9; i = 1

                    ! Stops reading table
                    case('endtable')
                        i=i-1
                        ncols = -1

                    case default
                        call logw("Unrecognized variable in crop file"//parFilePath//": "//label)
                end select

            ! Reading table...
            else if (ncols == 5) then
                val = trim(replace_str(label,'*',ftoa(no_value)))
                read(val,*) crop%gdd_prog(i), crop%kc_b_prog(i), crop%lai_prog(i), &
                          & crop%height_prog(i), crop%root_z_prog(i)
                crop%cn_prog(i) = no_value
                crop%fc_prog(i) = no_value
                crop%r_stress(i) = 0.0
                crop%ky_prog(i) = no_value
                i=i+1
            else if (ncols == 6) then
                val = trim(replace_str(label,'*',ftoa(no_value)))
                read(val,*) crop%gdd_prog(i), crop%kc_b_prog(i), crop%lai_prog(i), crop%height_prog(i), &
                          & crop%root_z_prog(i),crop%cn_prog(i)
                crop%fc_prog(i) = no_value
                crop%r_stress(i) = 0.0
                crop%ky_prog(i) = no_value
                i=i+1
            else if (ncols == 7) then
                val = trim(replace_str(label,'*',ftoa(no_value)))
                read(val,*) crop%gdd_prog(i), crop%kc_b_prog(i), crop%lai_prog(i), crop%height_prog(i), &
                          & crop%root_z_prog(i),crop%cn_prog(i),crop%fc_prog(i)
                crop%r_stress(i) = 0.0
                crop%ky_prog(i) = no_value
                i=i+1
            else if (ncols == 8) then
                val = trim(replace_str(label,'*',ftoa(no_value)))
                read(val,*) crop%gdd_prog(i), crop%kc_b_prog(i), crop%lai_prog(i), crop%height_prog(i), &
                          &crop%root_z_prog(i), crop%cn_prog(i), crop%fc_prog(i), crop%r_stress(i)
                crop%ky_prog(i) = no_value
                i=i+1
            else if (ncols == 9) then
                val = trim(replace_str(label,'*',ftoa(no_value)))
                read(val,*) crop%gdd_prog(i), crop%kc_b_prog(i), crop%lai_prog(i), crop%height_prog(i), &
                          & crop%root_z_prog(i), crop%cn_prog(i), crop%fc_prog(i), crop%r_stress(i), crop%ky_prog(i)
                i=i+1
            end if
        end if
    end do
    close(unit)

    ! resize parameters array
    call resize_1d_array(crop%gdd_prog,   i)
    call resize_1d_array(crop%kc_b_prog,   i)
    call resize_1d_array(crop%lai_prog,   i)
    call resize_1d_array(crop%height_prog,i)
    call resize_1d_array(crop%root_z_prog,i)
    call resize_1d_array(crop%ky_prog,    i)
    call resize_1d_array(crop%cn_prog,    i)
    call resize_1d_array(crop%fc_prog,    i)
    call resize_1d_array(crop%r_stress,   i)

    ! replace nodata with interpolated values
    crop%kc_b_prog    = fillMissingL(crop%kc_b_prog, crop%gdd_prog)
    crop%lai_prog    = fillMissingL(crop%lai_prog, crop%gdd_prog)
    crop%height_prog = fillMissingL(crop%height_prog, crop%gdd_prog)
    crop%root_z_prog = fillMissingL(crop%root_z_prog, crop%gdd_prog)
    crop%ky_prog     = fillMissingL(crop%ky_prog, crop%gdd_prog)
    crop%fc_prog     = fillMissingL(crop%fc_prog, crop%gdd_prog)
    crop%r_stress    = fillMissingL(crop%r_stress) ! use linear because plant stress resistance can gradually change according to the maturity

    ! adjust CN
    do i=1, size(crop%kc_b_prog)
        if (crop%cn_prog(i) == no_value) then
            crop%cn_prog(i) = 1.
            if (crop%kc_b_prog(i) == 0.) crop%cn_prog(i) = 0.
            if (crop%kc_b_prog(i) >= 0.45) crop%cn_prog(i) = 2.
        end if
    end do

    ! TODO: check if this method is correct
    crop%ky_prog(1) = crop%ky1 ! start phase
    crop%ky_prog(size(crop%ky_prog)) = crop%ky4 ! ending phase
    do i=1, size(crop%kc_b_prog)
        if (crop%ky_prog(i) == no_value) then
            if (crop%kc_b_prog(i) < 0.45) crop%ky_prog(i) = crop%ky2 ! in the low-middle development
            if (crop%kc_b_prog(i) >= 0.45) crop%ky_prog(i) = crop%ky3 ! in the high-middle development
        end if
    end do

    ! cover fraction also follows a special approach (unlike lai, height etc which use GDD)

end subroutine read_crop_file

! Fills missing soil hydraulic parameters from one explicit source per layer.
subroutine fill_missing_soil_params(db)
    type(soil_properties_database), intent(inout) :: db(:)
    real(rk) :: psi_fc_mm, psi_wp_mm
    integer  :: p, ly, n_done, m_done, a_done
    integer  :: fc_done, wp_done
    integer  :: theta_source_done, vg_source_done, both_done
    real(rk), parameter :: g_mps2 = 9.80665_rk
    logical :: theta_complete, vg_complete

    n_done = 0; m_done = 0; a_done = 0
    fc_done = 0; wp_done = 0
    theta_source_done = 0; vg_source_done = 0; both_done = 0

    ! kPa expressed as water head in mm: 1 kPa = (1000/g) mm
    psi_fc_mm = 33._rk * (1000._rk / g_mps2)
    psi_wp_mm = 1500._rk * (1000._rk / g_mps2)

    do p = 1, size(db)
        if (db(p)%id == 0) cycle ! Empty entry (remember that size(db) can be higher than the actual number of profiles)

        do ly = 1, db(p)%num_layers
            theta_complete = theta_set_is_complete(db(p), ly)
            vg_complete = vg_set_is_complete(db(p), ly)

            if (theta_complete .and. vg_complete) then
                call ensure_vg_m(db(p), ly, m_done)
                call overwrite_fc_wp_from_vg(db(p), ly, psi_fc_mm, psi_wp_mm, fc_done, wp_done)
                both_done = both_done + 1
                vg_source_done = vg_source_done + 1
            else if (vg_complete) then
                call ensure_vg_m(db(p), ly, m_done)
                call overwrite_fc_wp_from_vg(db(p), ly, psi_fc_mm, psi_wp_mm, fc_done, wp_done)
                vg_source_done = vg_source_done + 1
            else if (theta_complete) then
                call fill_missing_vg_values(db(p), ly, psi_fc_mm, n_done, m_done, a_done)
                theta_source_done = theta_source_done + 1
            end if

            call require_complete_soil_layer(db(p), ly)
        end do

        db(p)%tew = max(0._rk, (db(p)%t_fc(1) - max(0.5_rk * db(p)%t_wp(1), db(p)%t_res(1))) * db(p)%thickness(1))
        db(p)%rew = db(p)%tew * 0.4_rk
    end do

    if (arg%verbose) then
        if (theta_source_done > 0) call logi('Used complete theta values as the source for '//itop(theta_source_done)//&
            &' soil layers and filled missing van Genuchten parameters.')
        if (vg_source_done > 0) call logi('Used van Genuchten alpha and n as the source for '//itop(vg_source_done)//&
            &' soil layers and filled missing theta values.')
        if (n_done > 0) call logw('Assigned a generic van Genuchten "n" parameter for '//itop(n_done)//&
            &' soil layers (no input data was found for these layers in '//trim(paths%soil_db)//').')
        if (m_done > 0) call logi('Calculated van Genuchten "m" for '//itop(m_done)//&
            &' soil layers (no input data was found for these layers in '//trim(paths%soil_db)//').')
        if (a_done > 0) call logi('Calculated van Genuchten "alpha" for '//itop(a_done)//&
            &' soil layers (no input data was found for these layers in '//trim(paths%soil_db)//').')
        if (fc_done > 0) call logi('Calculated theta at field capacity for '//itop(fc_done)//&
            &' soil layers (no input data was found for these layers in '//trim(paths%soil_db)//').')
        if (wp_done > 0) call logi('Calculated theta at wilting point for '//itop(wp_done)//&
            &' soil layers (no input data was found for these layers in '//trim(paths%soil_db)//').')
    end if

    if (both_done > 0) call logw('Both complete theta values and van Genuchten alpha+n were provided for '//&
        & itop(both_done)//' soil layers in '//trim(paths%soil_db)//'. IdrAgra used t_res+t_sat+alpha+n &
        &as the source and recalculated t_fc and t_wp.')
end subroutine fill_missing_soil_params

subroutine fill_missing_vg_values(profile, ly, psi_fc_mm, n_done, m_done, a_done)
    type(soil_properties_database), intent(inout) :: profile
    integer, intent(in) :: ly
    real(rk), intent(in) :: psi_fc_mm
    integer, intent(inout) :: n_done, m_done, a_done
    real(rk) :: se_fc

    if (profile%vg(ly)%n == no_value) then
        profile%vg(ly)%n = 1.56_rk ! reference value for loam soil
        n_done = n_done + 1
    end if

    call ensure_vg_m(profile, ly, m_done)

    if (profile%vg(ly)%a == no_value .and. profile%t_sat(ly) /= profile%t_res(ly)) then
        se_fc = (profile%t_fc(ly) - profile%t_res(ly)) / (profile%t_sat(ly) - profile%t_res(ly))
        if (se_fc > 0._rk .and. se_fc < 1._rk) then
            profile%vg(ly)%a = ((se_fc**(-1._rk / profile%vg(ly)%m) - 1._rk) ** &
                              & (1._rk / profile%vg(ly)%n)) / psi_fc_mm
            a_done = a_done + 1
        end if
    end if
end subroutine fill_missing_vg_values

subroutine ensure_vg_m(profile, ly, m_done)
    type(soil_properties_database), intent(inout) :: profile
    integer, intent(in) :: ly
    integer, intent(inout) :: m_done

    if (profile%vg(ly)%m == no_value) then
        profile%vg(ly)%m = 1._rk - 1._rk / profile%vg(ly)%n
        m_done = m_done + 1
    end if
end subroutine ensure_vg_m

subroutine overwrite_fc_wp_from_vg(profile, ly, psi_fc_mm, psi_wp_mm, fc_done, wp_done)
    type(soil_properties_database), intent(inout) :: profile
    integer, intent(in) :: ly
    real(rk), intent(in) :: psi_fc_mm, psi_wp_mm
    integer, intent(inout) :: fc_done, wp_done
    real(rk) :: se_fc, se_wp

    se_fc = vg_effective_saturation(profile%vg(ly)%a, profile%vg(ly)%n, profile%vg(ly)%m, psi_fc_mm)
    se_wp = vg_effective_saturation(profile%vg(ly)%a, profile%vg(ly)%n, profile%vg(ly)%m, psi_wp_mm)

    profile%t_fc(ly) = theta_from_effective_saturation(profile%t_sat(ly), profile%t_res(ly), se_fc)
    profile%t_wp(ly) = theta_from_effective_saturation(profile%t_sat(ly), profile%t_res(ly), se_wp)
    fc_done = fc_done + 1
    wp_done = wp_done + 1
end subroutine overwrite_fc_wp_from_vg

pure real(rk) function vg_effective_saturation(alpha, n, m, psi_mm)
    real(rk), intent(in) :: alpha, n, m, psi_mm
    vg_effective_saturation = (1._rk + (alpha * psi_mm)**n)**(-m)
end function vg_effective_saturation

pure real(rk) function theta_from_effective_saturation(t_sat, t_res, se)
    real(rk), intent(in) :: t_sat, t_res, se
    theta_from_effective_saturation = t_res + se * (t_sat - t_res)
end function theta_from_effective_saturation

pure logical function theta_set_is_complete(profile, ly)
    type(soil_properties_database), intent(in) :: profile
    integer, intent(in) :: ly

    theta_set_is_complete = profile%t_sat(ly) /= no_value .and. profile%t_fc(ly) /= no_value .and. &
                          & profile%t_wp(ly) /= no_value .and. profile%t_res(ly) /= no_value
end function theta_set_is_complete

pure logical function vg_set_is_complete(profile, ly)
    type(soil_properties_database), intent(in) :: profile
    integer, intent(in) :: ly

    vg_set_is_complete = profile%t_sat(ly) /= no_value .and. profile%t_res(ly) /= no_value .and. &
                       & profile%vg(ly)%a /= no_value .and. profile%vg(ly)%n /= no_value
end function vg_set_is_complete

subroutine require_complete_soil_layer(profile, ly)
    type(soil_properties_database), intent(in) :: profile
    integer, intent(in) :: ly

    if (profile%t_sat(ly) /= no_value .and. profile%t_fc(ly) /= no_value .and. &
        profile%t_wp(ly) /= no_value .and. profile%t_res(ly) /= no_value .and. &
        profile%vg(ly)%n /= no_value .and. profile%vg(ly)%m /= no_value .and. &
        profile%vg(ly)%a /= no_value) return

    if (profile%vg(ly)%a /= no_value .and. profile%vg(ly)%n /= no_value .and. .not. vg_set_is_complete(profile, ly)) then
        call loge('Could not infer all theta values for soil id'//itop(profile%id)//', layer'//itop(ly)//&
            &'. Alpha and n define the van Genuchten curve shape, but t_sat and t_res are still needed as endpoints. &
            &Provide either t_res+t_sat+alpha+n or t_res+t_sat+t_wp+t_fc in '//trim(paths%soil_db)//'.')
    else
        call loge('Could not infer all soil hydraulic parameters for soil id'//itop(profile%id)//&
            &', layer'//itop(ly)//'. Provide either t_res+t_sat+alpha+n or t_res+t_sat+t_wp+t_fc in '//&
            & trim(paths%soil_db)//'.')
    end if
    call pause_and_stop
end subroutine require_complete_soil_layer

subroutine initialize_soil_geometry_cache(db)
    type(soil_properties_database), intent(inout) :: db(:)
    integer :: p, ly
    real(rk) :: cum_depth

    do p = 1, size(db)
        if (db(p)%id == 0) cycle

        if (allocated(db(p)%geom%bot_mm)) deallocate(db(p)%geom%bot_mm)
        if (allocated(db(p)%geom%z_mid)) deallocate(db(p)%geom%z_mid)
        allocate(db(p)%geom%bot_mm(db(p)%num_layers))
        allocate(db(p)%geom%z_mid(db(p)%num_layers))

        cum_depth = 0._rk
        do ly = 1, db(p)%num_layers
            db(p)%geom%bot_mm(ly) = cum_depth + db(p)%thickness(ly)
            db(p)%geom%z_mid(ly) = -0.5_rk * (cum_depth + db(p)%geom%bot_mm(ly))
            cum_depth = db(p)%geom%bot_mm(ly)
        end do
    end do
end subroutine initialize_soil_geometry_cache

subroutine initialize_vg_smooth_cache(db)
    type(soil_properties_database), intent(inout) :: db(:)
    integer :: p, ly

    do p = 1, size(db)
        if (db(p)%id == 0) cycle

        if (allocated(db(p)%vg_smooth)) deallocate(db(p)%vg_smooth)
        allocate(db(p)%vg_smooth(db(p)%num_layers))

        do ly = 1, db(p)%num_layers
            call build_vg_smoothing_constants(db(p)%vg(ly)%a, db(p)%vg(ly)%n, db(p)%vg(ly)%m,      &
                                            & db(p)%t_res(ly), db(p)%t_sat(ly), db(p)%vg_smooth(ly))
        end do
    end do
end subroutine initialize_vg_smooth_cache

pure subroutine build_vg_smoothing_constants(alpha, n, m, t_res, t_sat, cache)
    real(rk), intent(in) :: alpha, n, m, t_res, t_sat
    type(vg_smoothing_cache), intent(out) :: cache
    real(rk) :: psi_smooth_start, se_smooth_start ! psi (mm) and effective saturation (-) at the start of the smoothing band

    if (pars%psi_sat_smoothing_mm <= 0._rk) then
        cache%t_smooth_start = t_sat
        cache%dt_dpsi_smooth_start = 0._rk
        return
    end if

    psi_smooth_start = -pars%psi_sat_smoothing_mm

    se_smooth_start = (1._rk + (alpha * abs(psi_smooth_start))**n)**(-m)
    cache%t_smooth_start = t_res + se_smooth_start * (t_sat - t_res)
    cache%dt_dpsi_smooth_start = (t_sat - t_res) * m * n * alpha * (alpha * abs(psi_smooth_start))**(n-1._rk) * &
                               & (1._rk + (alpha * abs(psi_smooth_start))**n)**(-m-1._rk)
end subroutine build_vg_smoothing_constants

subroutine calc_hydr_soil_group(db)
    type(soil_properties_database), intent(inout) :: db(:)
    real(rk), parameter :: min_val = 0.01 ! beware the units! This is 0.01 μm/s
    real(rk), parameter :: u = 3600._rk/1000._rk ! Unit conversion to mm/h (i.e. actual_min_val = min_val*u)
    real(rk) :: cum_depth, imp_depth, h_w_tab, max_d, min_ksat, thr_1=0, thr_2=0, thr_3=0
    type(layer_info_for_HSG), allocatable :: lyr_data(:)
    integer :: p, l, imp_lyr, min_lyr, n_layers

    max_d = no_value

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
