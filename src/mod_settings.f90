module mod_settings
use mod_utility, only: rk, no_value, replace_str
use mod_spacetime, only: date, fill_date
implicit none
private
public :: read_user_options, options

type parameters
    real(rk) :: brooks_fit = 10.0 ! todo: actually depends on soil parameters - eventually move to soil_db, or calculate on the go
    real(rk) :: kc_min = 0.15     ! FAO recommends between 0.15 and 0.20. Could be set equal to kc_ini for each crop (crop_db).
    real(rk) :: signif_rain = 3   ! FAO56 recommends 3-4 mm
    real(rk) :: canopy_res = 70.039 ! todo: replace with co2 concentration
end type
type file_paths
    character(len=128) :: out_fold
    character(len=128) :: crop_fold
    character(len=128) :: irr_fold
    character(len=128) :: land_fold
    character(len=128) :: weath_fold

    character(len=32) :: hum_max
    character(len=32) :: hum_min
    character(len=32) :: rad
    character(len=32) :: rain
    character(len=32) :: temp_max
    character(len=32) :: temp_min
    character(len=32) :: wind

    character(len=32) :: no_crop
end type
type simulation_options
    integer :: sim_mode = 2       ! 0 = no irrigation, 1 = need mode, 4 = scheduled irrigation. Other modes are yet to be implemented.
    logical :: hourly_data        ! if .true., input data is in hourly format. Not implemented; possible feature
    logical :: eu_date            ! if .true., dates are written in output in dd/mm/yyyy format (instead of mm/dd/yyyy)
    type(date) :: start_date, end_date
    integer :: sim_length
    integer :: tot_cells
    integer :: n_iterations = 20  ! max number of soil balance iterations for each layer
    real(rk):: h_converg = 0.0001 ! steady state is assumed to have been reached when the difference between soil water in two consecutive iterations is smaller than this value
    integer :: fc_days = 4        ! number of days to use in precipitation forecast (excluding current day) ! todo: should this be a crop parameter? Also should include current day?
    type(parameters) :: param     ! todo: consider moving outside of options (although it would mean having two global variables instead of one)

    type(file_paths) :: pth

end type
type(simulation_options) :: options !GLOBAL VARIABLE!

contains

subroutine read_user_options(filename)
    character(len=*), intent(in) :: filename

    call read_settings_file(filename, options)

    options%start_date%day = 1; options%start_date%month = 1; options%start_date%year = 2020
    options%end_date%day = 31;  options%end_date%month = 12;  options%end_date%year = 2020
    ! uses day, month and year to get doy and weekday
    call fill_date(options%start_date)
    call fill_date(options%end_date)
    options%eu_date = .false.
end subroutine read_user_options

! Adapted from IdrAgra v2 (subroutine read_sim_parameters).
subroutine read_settings_file(filename, opt, par)
    character(len=*), intent(in) :: filename
    type(parameters), intent(out) :: par
    type(simulation_options), intent(out) :: opt

    character(len=516) :: line
    character(len=32) :: val
    character(len=300) :: comment, label
    integer :: split, ios, line_n = 0, i, j, k, actcroplen = 0, unit
    logical :: dir_exists
    integer, dimension(:), allocatable :: dummy
    character(len=300) :: dir_ic, dir_fc

    dir_ic = opt%sim%initial_condition
    dir_fc = opt%sim%final_condition
    allocate(opt%sim%clock(3))

    open(newunit=unit, file=trim(filename), status="old", action="read", IOSTAT = ios)

    if (ios /= 0 ) then
        print *, 'Cannot open file ', trim(filename), '. The specified file does not exist.'
        stop
    end if

    do while (ios == 0)
        read(unit, '(A)', iostat=ios) line
        if (ios == 0) then
            line_n = line_n + 1
            ! remove white spaces before and after string sequences
            line = trim(line)
            ! check if there are comment and get only left side of the row
            split = scan(line, '#')
            if (split /= 0) then
                comment = line(split+1:)
                line = line(1:split-1)
            end if
            ! if buffer is different from blank string, parse it
            if (line /= '') then
                call lower_case(line)
                split = scan(line, '=')
                label = line(1:split-1)
                val = line(split+1:)
                select case (label)
                    case ('outputpath')
                        read(val, *, iostat=ios) opt%pth%out_fold
                        opt%pth%out_fold = replace_str(opt%pth%out_fold, "\\", delimiter)
                        inquire(file=trim(opt%sim%path), exist=dir_exists)   ! dir_exists will be TRUE if the directory exists
                        if (dir_exists .eqv. .true.) then
                            print *,'The directory ', trim(opt%sim%path), ' already exists and will be updated'
                            print *, " <enter> to continue "
                            read *
                        else
                            call make_dir(opt%sim%path)
                        end if
                    case ('inputpath') ! path to spazialized input files !
                        read(val, *, iostat=ios) opt%sim%input_path
                        opt%sim%input_path = replace_str(opt%sim%input_path, "\\", = delimiter)
                    case ('meteopath') ! path to meteo files !
                        read(val, *, iostat=ios) opt%sim%meteo_path
                        opt%sim%meteo_path = replace_str(opt%sim%meteo_path, "\\", = delimiter)
                    case ('meteofilename') ! name of the file with the list of weather station !
                        read(val, *, iostat=ios) opt%sim%ws_list_fn
                    case ('phenopath') ! path to the phenophase files !
                        read(val, *, iostat=ios) opt%sim%pheno_path
                        opt%sim%pheno_path = replace_str(opt%sim%pheno_path, "\\", = delimiter)
                    case ('phenofileroot') ! the sub string to use as root of phenophase subfolder !
                        read(val, *, iostat=ios) opt%sim%pheno_root
                    case ('irrmethpath') ! path to meteo files !
                        read(val, *, iostat=ios) opt%sim%irr_met_path
                        opt%sim%irr_met_path = replace_str(opt%sim%irr_met_path, "\\", = delimiter)
                    case ('irrmethfilename') ! name of the file with the list of weather station !
                        read(val, *, iostat=ios) opt%sim%irr_met_list_fn
                    case ('watsourpath') ! path to water sources subfolder
                        read(val, *, iostat=ios) opt%sim%watsour_path
                        opt%sim%watsour_path = replace_str(opt%sim%watsour_path, "\\", = delimiter)
                    case ('mode') ! running mode: 0 - no irrigation; 1 - consumption; 2 - water needs to field capacity; 3 - water needs with fixed volume
                        read(val, *, iostat=ios) opt%sim%mode
                        ! if no irrigation set startIrrSeason and endIrrSeason to -1
                        if (opt%sim%mode == 0) then
                            opt%sim%start_irr_season = -1
                            opt%sim%end_irr_season = -1
                        end if
                    case ('initialthetaflag') ! T: read init moisture from external file
                        read(val, *, iostat=ios) opt%sim%f_init_wc
                    case ('finalthetaflag') ! T: if final soil moisture condition is written on files, F if not
                        read(val, *, iostat=ios) opt%sim%f_theta_out
                    case ('startsimulation')    ! date of start simulation
                        read (val, *, iostat=ios)
                        call split_date(val, opt%sim%start_simulation)
                        opt%sim%start_simulation%doy = calc_doy(opt%sim%start_simulation%day, opt%sim%start_simulation%month, &
                            & opt%sim%start_simulation%year)
                    case ('endsimulation')    ! date of end simulation
                        read (val, *, iostat=ios)
                        call split_date(val, opt%sim%end_simulation)
                        opt%sim%end_simulation%doy = calc_doy(opt%sim%end_simulation%day, opt%sim%end_simulation%month, &
                            & opt%sim%end_simulation%year)
                    case ('initialconditionpath') ! path to initial condition input files !
                        read(val, *, iostat=ios) opt%sim%initial_condition
                        opt%sim%initial_condition = replace_str(opt%sim%initial_condition, "\\", = delimiter)
                        inquire(FILE=trim(opt%sim%initial_condition), EXIST=dir_exists)   ! dir_exists will be TRUE if the directory exists
                        if (dir_exists .eqv. .false.) then
                            print *,'The directory ', trim(opt%sim%initial_condition),&
                            ' does not exist. No initial condition can be uploaded.'
                            print *, 'Execution will be aborted...'
                            stop
                        end if
                    case ('initialcondition') ! initial condition input filenames (root)
                        read(val, *, iostat=ios) opt%sim%thetaI_0_fn
                        opt%sim%thetaI_0_fn = trim(opt%sim%thetaI_0_fn)//'I'
                        read(val, *, iostat=ios) opt%sim%thetaII_0_fn
                        opt%sim%thetaII_0_fn = trim(opt%sim%thetaII_0_fn)//'II'
                    case ('finalconditionpath') ! path to final condition input files !
                        read(val, *, iostat=ios) opt%sim%final_condition
                        opt%sim%final_condition = replace_str(opt%sim%final_condition &
                                            , "\\" &
                                            , = delimiter &
                                            )
                        inquire(FILE=trim(opt%sim%final_condition), EXIST=dir_exists)   ! dir_exists will be TRUE if the directory exists
                        if (dir_exists .eqv. .true.) then
                            print *,'The directory ', trim(opt%sim%final_condition), ' already exists and will be updated'
                        else
                            ! TODO: intrinsic 'system' non inclusa nello standard std2008
                            !call get_environment_variable('DELIMITER',delimiter)
                            !call system('mkdir '//delimiter//trim(xml%sim%final_condition))
                            call make_dir(opt%sim%final_condition)
                        end if
                    case ('finalcondition') ! final condition input filenames (root)
                        read(val, *, iostat=ios) opt%sim%thetaI_end_fn
                        opt%sim%thetaI_end_fn = trim(opt%sim%thetaI_end_fn)//'I'
                        read(val, *, iostat=ios) opt%sim%thetaII_end_fn
                        opt%sim%thetaII_end_fn = trim(opt%sim%thetaII_end_fn)//'II'
                    case ('capillaryflag') ! T: calculate capillary rise
                        read(val, *, iostat=ios) opt%sim%f_cap_rise
                    case('soilusevarflag') ! T: land use update yearly
                        read(val, *, iostat=ios) opt%sim%f_soiluse
                    case ('meteostatweightnum') ! number of weather stations
                        read(val, *, iostat=ios)opt%sim%n_ws
                    case ('meteostattotnum') ! number of areas of weather stations TODO: check
                        read(val, *, iostat=ios)opt%sim%n_voronoi
                    case ('monthlyflag') ! monthly outputs flag !
                        select case (trim(adjustl(val)))
                            case ('monthly', 'month', 'm', 't')
                                opt%sim%step_out = 0
                            case ('weekly', 'week', 'w')
                                opt%sim%step_out = 1
                            case ('periodic', 'f')
                                opt%sim%step_out = 2
                            case default
                                opt%sim%step_out = 0
                                print *, "Monthly output is printed"
                                read *
                        end select
                    case ('weekday')
                        select case (trim(adjustl(val)))
                            case ('monday', 'mon', '1')
                                opt%sim%weekday = 1
                            case ('tuesday', 'tue', '2')
                                opt%sim%weekday = 2
                            case ('wednesday', 'wed', '3')
                                opt%sim%weekday = 3
                            case ('thursday', 'thu', '4')
                                opt%sim%weekday = 4
                            case ('friday', 'fri', '5')
                                opt%sim%weekday = 5
                            case ('saturday', 'sat', '6')
                                opt%sim%weekday = 6
                            case ('sunday', 'sun', '7')
                                opt%sim%weekday = 7                                                                       
                            case default
                                opt%sim%weekday = 1
                                print *, "Weekly output is printed each Monday"
                                read *
                        end select
                    case ('startdate')
                        read(val, *, iostat=ios)opt%sim%clock(1)
                    case ('enddate')
                        read(val, *, iostat=ios)opt%sim%clock(2)
                    case ('deltadate')
                        read(val, *, iostat=ios)opt%sim%clock(3)
                    case ('soilusesnum') ! number of land uses to be processed
                        read(val, *, iostat=ios)opt%sim%n_lus
                    !!!! %AB% TODO: to be checked !!!!!!!!!!!!!!!!
                    case ('simulatedsoiluses') ! list of simulated soil uses
                        read (val, *, iostat=ios)
                        allocate(dummy(opt%sim%n_lus))
                        dummy = no_value
                        dummy = string_to_integers(val(2:len_trim(val)), " ")
                    ! case ('randsowdaysseed')
                    !           read(buffer, *, iostat=ios) xml%sim%rand_seed
                    case ('randsowdayssym')
                        select case (trim(adjustl(val)))
                            case ('symmetric', 's', '1', 't', 'true')
                                opt%sim%rand_symmetry = .true.
                            case ('asymmetric', 'as', '0', 'f', 'false')
                                opt%sim%rand_symmetry = .false.
                            case default
                                opt%sim%rand_symmetry = .true.
                                print *, "Emergence date is distributed symmetrically"
                                read *
                        end select
                    case ('randsowdayswind') ! range of sowinf!
                        read(val, *, iostat=ios) opt%sim%sowing_range
                    case ('forecast_day') ! Number days to consider for cumulative precipitation
                        read(val, *, iostat=ios)opt%sim%forecast_day
                    ! parameter for percolation booster
                    case ('01q_eva')  ! 10° percentile of the first layer
                        read(val, *, iostat=ios)opt%sim%quantiles(1,1)
                    case ('09q_eva')  ! 90° percentile of the first layer
                        read(val, *, iostat=ios)opt%sim%quantiles(1,2)
                    case ('01q_trasp')  ! 10° percentile of the second layer
                        read(val, *, iostat=ios)opt%sim%quantiles(2,1)
                    case ('09q_trasp')  ! 90° percentile of the second layer
                        read(val, *, iostat=ios)opt%sim%quantiles(2,2)
                    case ('startirrseason') ! start doy of irrigation season
                        read(val, *, iostat=ios)opt%sim%start_irr_season
                        if (opt%sim%mode == 0) opt%sim%start_irr_season = -1
                    case ('endirrseason') ! end doy of irrigation season
                        read(val, *, iostat=ios)opt%sim%end_irr_season
                        if (opt%sim%mode == 0) opt%sim%end_irr_season = -1
                    CASE ('lim_prec') ! Minimum meaningfull precipitation
                        READ(val, *, IOSTAT=ios)opt%sim%h_prec_lim
                    case ('zevap') ! Ze_fix: thickness of the first layer
                        read(val, *, iostat=ios)opt%depth%ze_fix
                    case ('zroot') ! Zr_fix: default thickness of the second layer
                        read(val, *, iostat=ios)opt%depth%zr_fix
                    case ('lambdacn') ! lambda_CN: coefficient for calculate the initial abstraction
                        read(val, *, iostat=ios)opt%sim%lambda_cn                       
                    case ('dtxmode') ! DTx mode calculation

                    
                    ! add new case to edit input files for irrigation
                    case ('watsources_fn') ! list of water sources for each irrigation units
                        read(val, *, iostat=ios) opt%sim%watsources_fn
                    case ('mon_sources_i_div_fn') ! dicharges series from superficial diversion
                        read(val, *, iostat=ios) opt%sim%mon_sources_i_div_fn
                    case ('mon_sources_ii_div_fn') ! dicharges series from superficial sources
                        read(val, *, iostat=ios) opt%sim%mon_sources_ii_div_fn
                    case ('int_reuse_div_fn') ! dicharges series from internal reuse
                        read(val, *, iostat=ios) opt%sim%int_reuse_div_fn
                    case ('cr_sources_list_fn') ! dicharges series from collective runtime sources
                        read(val, *, iostat=ios) opt%sim%cr_sources_list_fn
                    case ('irrdistr_list_fn') ! discharges distribution in irrigation units
                        read(val, *, iostat=ios) opt%sim%irrdistr_list_fn
                    case ('sched_irr_fn') ! distribution rules for scheduled irrigation
                        read(val, *, iostat=ios) opt%sim%sched_irr_fn

                    case default ! all other cases ... !
                        print *, 'Skipping invalid or obsolete label <',trim(label),'> at line', line_n, &
                            & ' of file: ', trim(filename)
                end select
            end if
        end if
    end do

    if (opt%sim%step_out == 1) then
        ! take into account the last week of the previos year and the first of the following year
        allocate(opt%sim%intervals(54))
    else if (opt%sim%step_out == 2) then
        allocate(opt%sim%intervals(int(((opt%sim%clock(2)-opt%sim%clock(1))/opt%sim%clock(3)))))
        opt%sim%intervals=opt%sim%clock(3)       
    end if

    if (opt%sim%initial_condition == dir_ic .and. opt%sim%input_path /= dir_ic) then
        opt%sim%initial_condition = opt%sim%input_path
    end if
    if (opt%sim%final_condition == dir_fc .and. opt%sim%path /= dir_fc) then
        opt%sim%final_condition = opt%sim%path
    end if

    close(unit)!

    if (allocated(dummy)) then
        actcroplen = size(dummy)
    else
        actcroplen = opt%sim%n_lus
        allocate(dummy(opt%sim%n_lus))
        dummy(1:opt%sim%n_lus) = (/(i, i=1, opt%sim%n_lus, 1)/)
    end if

    allocate(opt%sim%lu_list(actcroplen))
    k = 1
    do j = 1, actcroplen
        do i = k, opt%sim%n_lus
            if (dummy(i) /= no_value) then
                opt%sim%lu_list(j) = dummy(i)
                k = i + 1
                exit
            end if
        end do
    end do
    deallocate(dummy)

    allocate(dummy(opt%sim%n_lus))
    dummy(1:opt%sim%n_lus) = (/(i, i=1, opt%sim%n_lus, 1)/)
    do i = 1, actcroplen
        where (dummy == opt%sim%lu_list(i)) dummy = no_value
    end do

    allocate(opt%sim%no_lu_list(opt%sim%n_lus - actcroplen))
    k = 1
    
    do j = 1, size(opt%sim%no_lu_list)
        do i = k, opt%sim%n_lus
            if (dummy(i) /= no_value) then
                opt%sim%no_lu_list(j) = dummy(i)
                k = i + 1
                exit
            end if
        end do
    end do

    if (debug .eqv. .true.) then
        print *, "Simulated crop IDs:", opt%sim%lu_list
        print *, "Not simulated crop IDs:", opt%sim%no_lu_list
    end if
end subroutine read_settings_file

end module mod_settings