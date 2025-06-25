module mod_settings
use mod_utility, only: rk, no_value, replace_str, delimiter, lower_case, parse_input_line, count_string_elements
use mod_spacetime, only: date, fill_date, parse_date
implicit none
private
public :: read_user_options, options, params, paths

type parameters
    real(rk) :: brooks_fit  ! todo: actually depends on soil parameters - eventually move to soil_db, or calculate on the go
    real(rk) :: kc_min      ! FAO recommends between 0.15 and 0.20. Could be set equal to kc_ini for each crop (crop_db).
    real(rk) :: signif_rain ! FAO56 recommends 3-4 mm
    real(rk) :: canopy_res  ! todo: replace with co2 concentration
    integer :: n_iterations ! max number of soil balance iterations for each layer
    real(rk):: h_converg    ! steady state is assumed to have been reached when the difference between soil water in two consecutive iterations is smaller than this value
    integer :: fc_days      ! number of days to use in precipitation forecast (excluding current day) ! todo: should this be a crop parameter? Also should it include current day?
    integer :: rand_sow_days! number of days of window for sowing date randomization
end type
type(parameters) :: params          !GLOBAL VARIABLE!

type file_paths
    character(len=128) :: out_fold
    character(len=128) :: soil_fold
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

    character(len=32) :: soil_db
    character(len=32) :: land_db
    character(len=32) :: cell_info

    character(len=32) :: no_crop
    character(len=32) :: irr_methods_list
end type
type(file_paths) :: paths           !GLOBAL VARIABLE!

type simulation_options
    integer :: sim_mode     ! 0 = no irrigation, 1 = need mode, 4 = scheduled irrigation. Other modes are yet to be implemented.
    logical :: eu_date      ! if .true., dates are printed and received in dd/mm/yyyy format (instead of mm/dd/yyyy)
    type(date) :: start_date, end_date       ! simulation start and end dates
    type(date) :: irr_s_start, irr_s_end     ! irrigation season start and end dates todo: should depend on irrigation method? Or maybe on irrigation district?
    integer, allocatable :: control_cells(:) ! IDs of control cells. Additional outputs are printed for these cells.

    integer :: sim_length
    integer :: tot_cells
end type
type(simulation_options) :: options !GLOBAL VARIABLE!

contains

subroutine read_user_options(filename)
    character(len=*), intent(in) :: filename
    logical :: overwriting

    call read_settings_file(filename, options, params, paths)

    inquire(file = trim(paths%out_fold), exist = overwriting)
    if (overwriting) then
        print *, 'Warning: the specified output directory already exists and will be overwritten.'
!        print *, 'Press any key if you whish to continue.' todo: restore in release version
!        read *
    else
        print *, 'Creating output directory: ', trim(paths%out_fold)
        call execute_command_line('mkdir ' //paths%out_fold) ! todo: does this work on every os?
    end if

end subroutine read_user_options

! Adapted from IdrAgra v2 (subroutine read_sim_parameters).
subroutine read_settings_file(filename, opt, par, pth)
    character(len=*), intent(in) :: filename
    type(simulation_options), intent(out) :: opt
    type(parameters), intent(out) :: par
    type(file_paths), intent(out) :: pth

    character(len=512) :: line
    character(len=256) :: val, comment
    character(len=32) :: label
    character(len=10) :: date_string
    integer :: ios, line_n = 0, unit, n_contr_cells
    logical :: eu_flag_set = .false. ! warns user if a date is being read before the format has been set

    ! Set defaults
    opt%eu_date = .false.

    open(newunit=unit, file=trim(filename), status="old", action="read", iostat=ios)
    if (ios /= 0 ) then
        print *, 'Cannot open file ', trim(filename), '. The specified file does not exist.'
        stop
    end if

    do while (ios == 0)
        read(unit, '(A)', iostat=ios) line ! Each line is structured as "label = value # comment"
        if (ios /= 0) exit
        line_n = line_n + 1

        call parse_input_line(line, label, val, comment)
        if (label == '') cycle

        select case (label)

            ! ########## Settings ##########
            case ('eu_date')
                if (index(val, 'T') > 0 .or. index(val, 't') > 0) then
                    opt%eu_date = .true.
                else
                    opt%eu_date = .false.
                end if
                eu_flag_set = .true.
            case ('mode')
                read(val, *, iostat=ios) opt%sim_mode
            case ('startdate')
                if (.not. eu_flag_set) then
                    print *, "Date format must be set before reading any date!"
                    stop
                end if
                date_string = trim(val)
                opt%start_date = parse_date(date_string, opt%eu_date)
            case ('enddate')
                if (.not. eu_flag_set) then
                    print *, "Date format must be set before reading any date!"
                    stop
                end if
                date_string = trim(val)
                opt%end_date = parse_date(date_string, opt%eu_date)
            case ('startirrseason')
                if (.not. eu_flag_set) then
                    print *, "Date format must be set before reading any date!"
                    stop
                end if
                date_string = trim(val)
                opt%irr_s_start = parse_date(date_string, opt%eu_date)
            case ('endirrseason')
                if (.not. eu_flag_set) then
                    print *, "Date format must be set before reading any date!"
                    stop
                end if
                date_string = trim(val)
                opt%irr_s_end = parse_date(date_string, opt%eu_date)
            case('controlcells')
                call count_string_elements(val, n_contr_cells)
                allocate(opt%control_cells(n_contr_cells))
                read (val, *, iostat=ios) opt%control_cells

            ! ########## Parameters ##########
            case ('maxiterations')
                read(val, *, iostat=ios) par%n_iterations
            case ('iterationsconverg')
                read(val, *, iostat=ios) par%h_converg
            case ('forecastdays')
                read(val, *, iostat=ios) par%fc_days
            case ('brookspercolfit')
                read(val, *, iostat=ios) par%brooks_fit
            case ('kc_min')
                read(val, *, iostat=ios) par%kc_min
            case ('significantrain')
                read(val, *, iostat=ios) par%signif_rain
            case ('canopyresistance')
                read(val, *, iostat=ios) par%canopy_res
            case ('randsowdayswind')
                read(val, *, iostat=ios) par%rand_sow_days

            ! ########## Paths ##########
            case ('outputpath')
                read(val, *, iostat=ios) pth%out_fold
                pth%out_fold = replace_str(pth%out_fold, "\\", delimiter)
            case ('soilpath')
                read(val, *, iostat=ios) pth%soil_fold
                pth%soil_fold = replace_str(pth%soil_fold, "\\", delimiter)
            case ('croppath','cropspath')
                read(val, *, iostat=ios) pth%crop_fold
                pth%crop_fold = replace_str(pth%crop_fold, "\\", delimiter)
            case ('irrigationpath')
                read(val, *, iostat=ios) pth%irr_fold
                pth%irr_fold = replace_str(pth%irr_fold, "\\", delimiter)
            case ('landusepath')
                read(val, *, iostat=ios) pth%land_fold
                pth%land_fold = replace_str(pth%land_fold, "\\", delimiter)
            case ('weatherpath')
                read(val, *, iostat=ios) pth%weath_fold
                pth%weath_fold = replace_str(pth%weath_fold, "\\", delimiter)
            case ('soildb')
                read(val, *, iostat=ios) pth%soil_db
            case ('landdb')
                read(val, *, iostat=ios) pth%land_db
            case ('cellinfo')
                read(val, *, iostat=ios) pth%cell_info
            case ('maxhumidity')
                read(val, *, iostat=ios) pth%hum_max
            case ('minhumidity')
                read(val, *, iostat=ios) pth%hum_min
            case ('radiation')
                read(val, *, iostat=ios) pth%rad
            case ('rain')
                read(val, *, iostat=ios) pth%rain
            case ('maxtemperature')
                read(val, *, iostat=ios) pth%temp_max
            case ('mintemperature')
                read(val, *, iostat=ios) pth%temp_min
            case ('windspeed')
                read(val, *, iostat=ios) pth%wind
            case ('irrmethfilename')
                read(val, *, iostat=ios) pth%irr_methods_list
            case ('NoCrop')
                read(val, *, iostat=ios) pth%no_crop
            case default
        end select
    end do
    close(unit)
end subroutine read_settings_file

end module mod_settings