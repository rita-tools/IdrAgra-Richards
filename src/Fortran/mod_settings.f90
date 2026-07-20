module mod_settings
use mod_utility, only: rk, no_value, replace_str, lower_case, parse_input_line, count_string_elements, lower_case, &
                     & itoa, ftoa, pause_and_stop, assign_value
use mod_technical, only: os, delimiter, wait_for_input, get_work_folder_name
use mod_spacetime, only: date_type, parse_date, parse_season_date, date_to_ordinal, is_date_string_yearless
use mod_logger, only: log_error, log_warn, log_info, log_level, logw, loge, logi
implicit none
private
public :: read_user_options, opts, pars, paths, print_arguments_help, look_for_command_arguments, arg, is_control_cell

type parameters
    real(rk) :: kc_min          ! FAO recommends between 0.15 and 0.20. Could be set equal to kc_ini for each crop (crop_db).
    real(rk) :: signif_rain     ! FAO56 recommends 3-4 mm
    real(rk) :: canopy_res_fixd ! Canopy resistance value used if is_canopy_res_fixed
    integer :: fc_days          ! number of days to use in precipitation forecast (excluding current day) ! todo: should this be a crop parameter?

    real(rk) :: h_pond_max = 0._rk               ! [mm] Surface outlet threshold for pond drainage. Can be overridden by irr_db values.
    real(rk) :: pond_excess_half_life = 1._rk    ! [h] Half-life of pond water above the outlet threshold at zero slope.
    real(rk) :: pond_drain_slope_factor = 10._rk ! [-] Multiplier for the sqrt(slope) increase in pond drainage.

    ! These parameters describe how eligible pond water is routed when the explicit
    ! preferential-flow option is enabled. A zero maximum rate admits no water.
    real(rk) :: pf_max_rate = 0._rk                ! [mm/h] Maximum pond intake into preferential pathways.
    real(rk) :: pf_pond_threshold = 10._rk         ! [mm] Minimum pond depth required to trigger preferential intake.
    real(rk) :: pf_bypass_fraction = 0.1_rk! [-] Intake fraction routed directly below the model profile.

    integer :: max_hr_splits = 0 ! [-] Maximum number of times an hour can be halved if stable state isn't reached.
    integer :: n_iterations ! [-] During layer balance solving, the model will run up to this number of iterations at each time-step to try reaching a stable state.
    integer :: max_line_search_attempts = 4 ! [-] Maximum damping candidates tested inside each Picard iteration.
    real(rk) :: h_converg   ! [mm] Steady state is assumed to have been reached when when layer moisture in two subsequent iterations differ by less than this value.
    real(rk) :: mualem_l = 0.5_rk ! mualem's pore-connectivity parameter, used to calculate hydraulic conductivity from soil moisture. 0.5 is a common default. todo: consider exposing this and/or moving it to soil parameters
    real(rk) :: psi_relax = 0.5_rk ! [-] under-relaxation factor for Picard pressure-head updates (0.05<psi_relax<=1) ! todo: unused?
    real(rk) :: psi_sat_smoothing_mm = 0.1_rk ! [mm] numerical smoothing width below saturation.
end type
type(parameters) :: pars        !GLOBAL VARIABLE!

type file_paths
    character(len=1024) :: wd        ! Full path to the working directory
    character(len=128) :: out_fold   ! Path to the output folder                (from wd - working directory)
    character(len=128) :: soil_fold  ! Path to the soil input folder            (from wd)
    character(len=128) :: crop_fold  ! Path to the crop input folder            (from wd)
    character(len=128) :: irr_methods_fold ! Path to irrigation method files    (from wd)
    character(len=128) :: irr_network_fold ! Path to distribution network files (from wd)
    character(len=128) :: irr_turns_fold   ! Path to irrigation turn files      (from wd)
    character(len=128) :: land_fold  ! Path to the land use input folder        (from wd)
    character(len=128) :: weath_fold ! Path to the weather input folder         (from wd)

    character(len=64) :: hum_max  ! max humidity filename    (located in weath_fold)
    character(len=64) :: hum_min  ! min humidity filename    (located in weath_fold)
    character(len=64) :: rad      ! radiation filename       (located in weath_fold)
    character(len=64) :: rain     ! precipitation filename   (located in weath_fold)
    character(len=64) :: temp_max ! max temperature filename (located in weath_fold)
    character(len=64) :: temp_min ! min temperature filename (located in weath_fold)
    character(len=64) :: wind     ! wind speed filename      (located in weath_fold)

    character(len=64) :: soil_db  ! Name of the soil profiles database file (located in soil_fold)
    character(len=64) :: land_db  ! Name of the landuse database file (located in land_fold)
    character(len=64) :: cell_info! Name of the file in which information for each simulation cell is found (located in wd)
    character(len=64) :: dtbls    ! Name of the decision tables file (located in wd)

    character(len=64) :: no_crop         ! Name of the "no crop" parameters file (e.g. 0_empty_crop.tab) (located in crop_fold)
    character(len=64) :: init_condition = '' ! Name of the initial condition file (located in soil_fold)
    character(len=64) :: co2_conc        ! Name of the co2 concentration file (located in weath_fold)

    character(len=128) :: wtab_fold ! Path to the water table input folder (from wd)
    character(len=64) :: wtable     ! Name of the water table depth file (located in wtab_fold)
end type
type(file_paths) :: paths           !GLOBAL VARIABLE!

type simulation_options
    ! read in input
    character(len=64) :: proj_name = ''     ! name of the project
    type(date_type) :: start_date, end_date      ! simulation start and end dates
    type(date_type) :: irr_s_start, irr_s_end    ! irrigation season start and end dates todo: should depend on irrigation method? Or maybe on irrigation unit?
    integer, allocatable :: control_cells(:)! IDs of control cells. Additional outputs are printed for these cells.
    logical :: simulate_control_cells_only = .false. ! standalone-only debugging/calibration shortcut
    character(len=1) :: separator           ! separator to use in .csv files - e.g. , ;
    character(len=16) :: time_step = 'daily'! time step for printing summary outputs - daily, weekly, monthly, yearly, custom.
    integer :: output_every_days = 1        ! used when time_step = custom.
    logical :: needs_warmup                 ! if .true., the first year of the simulation will be run warmup_years extra times without generating outputs.
    integer :: warmup_years = 0             ! number of warmup years to run before starting the actual simulation.
    logical :: print_warmup = .false.       ! if .true., prints outputs relative to the warmup period.
    logical :: is_canopy_res_fixed          ! if .true., the canopy resistance value is read in parameters file. Else, a path to file co2_conc is required
    logical :: needs_modflow_sim = .false.  ! if .true., python launches a MODFLOW simulation running in parallel with IdrAgra.
    logical :: wtable_is_measured = .false. ! if .true., water table depth is read from input files instead of being provided by MODFLOW.
    logical :: use_water_availability = .false. ! if .true., irrigation is constrained by IU water availability (distribution network).
    logical :: use_irrigation_turns = .false.   ! if .true., irrigation is constrained by IU turn calendars.
    logical :: iu_flow_only_in_turn = .true.    ! if .true., network flow cannot pass through out-of-turn IUs (flow is redistributed to sibling nodes).
    logical :: print_spatial_et0 = .true.       ! if .true., prints et0.csv with one row per output period and one column per cell.
    logical :: print_spatial_irrigation = .true.
    logical :: print_spatial_transpiration_actual = .true.
    logical :: print_spatial_transpiration_potential = .true.
    logical :: print_spatial_evaporation = .true.
    logical :: use_weighted_k = .false.      ! if .true., the average hydraulic conductivity between two layers depends on the relative thickness of the two layers (i.e. thick layers weight more).
    logical :: use_preferential_flow = .false. ! if .true., routes eligible pond water through the preferential-flow system.

    ! filled at runtime
    integer :: sim_length
    integer :: tot_cells
    integer :: warmup_days
    logical :: irr_season_is_recurring      ! if .true., irrigation season repeats every year using only month/day.
end type
type(simulation_options) :: opts !GLOBAL VARIABLE!

type command_line_arguments
    logical :: verbose         ! "debug mode"; prints extra information on screen and in output ! todo: consider splitting this into "verbose" and "cautious", where cautious performs time-consuming checks (e.g. file format, arguments present ik keyword evaluation) and verbose is all about printing more stuff
    logical :: succint         ! Prints minimal outputs, i.e. only those related to irrigation
    logical :: help            ! Prints information regarding possible arguments on startup
    logical :: preview         ! Prints all parameters on screen after finishing initialization
    logical :: reckless        ! Overwrites output directory without asking the user for confirmation
    logical :: custom_filename ! Reads arg%options_file instead of "idragra_parameters.txt"
    character(len=64) :: options_file
end type
type(command_line_arguments) :: arg !GLOBAL VARIABLE!

contains

! Reads command-line arguments
subroutine look_for_command_arguments()
    integer :: i = 0, ios = 0
    character(len=64) :: argument

    ! Assumes that there are no arguments by default
    arg%verbose = .false.; arg%succint = .false.; arg%reckless = .false.
    arg%help = .false.; arg%preview = .false.; arg%custom_filename = .false.

    ! Looks for arguments (i.e. words starting with "-") and switches appropriate flags if found
    do while (ios == 0)
        i = i + 1
        call get_command_argument(i, argument, status=ios)
        if (argument(1:1) /= '-') cycle
        argument = lower_case(argument)
        select case(argument)
            case('-verbose', '-v')
                arg%verbose = .true.
            case('-summary', '-succint', '-s')
                arg%succint = .true.
            case('-help', '-h')
                arg%help = .true.
            case('-preview', '-parameters', '-p')
                arg%preview = .true.
            case('-reckless', '-r')
                arg%reckless = .true.
            case('-filename', '-f')
                i = i + 1
                call get_command_argument(i, argument)
                arg%custom_filename = .true.
                arg%options_file = argument
            case('-log', '-l')
                i = i + 1
                call get_command_argument(i, argument)
                select case(lower_case(argument))
                    case('error', 'err', 'e');    log_level = log_error
                    case('warning', 'warn', 'w'); log_level = log_warn
                    case('info', 'i', 'all');     log_level = log_info
                    case default
                        call logw('-log argument "'//trim(argument)//'" is not recognized. Using default log level (info).')
                        log_level = log_info
                end select
            case default
                call logw('Command line argument "'//trim(argument)//'" is not recognized.')
                call print_arguments_help()
        end select
    end do

    if (arg%verbose .and. arg%succint) then
        call logw('Command linearguments -v and -s are mutually exclusive. -s will be ignored.')
        arg%succint = .false.
    end if
end subroutine look_for_command_arguments

subroutine print_arguments_help()
    print *, ''
    print *, "-----------------------------------------------------------------------"
    print *, "You can add command line arguments to modify the program's behaviour."
    print *, 'See the user manual for additional information. Available options:'
    print *, '-h, -help: prints this information on startup'
    print *, '-p, -preview: shows all parameters after reading configuration files'
    print *, '-v, -verbose: "debug mode"; prints extra information on screen and in output'
    print *, '-s, -succint: prints minimal outputs, i.e. only those related to irrigation'
    print *, '-r, -reckless: overwrites output directory without asking the user for confirmation'
    print *, '-f, -filename <parameters> : reads file <parameters> instead of idragra_parameters.txt'
    print *, "-----------------------------------------------------------------------"
    call wait_for_input()
end subroutine print_arguments_help

subroutine read_user_options(sim_path, filename)
    character(len=*), intent(in) :: sim_path, filename
    logical :: overwriting

    call read_settings_file(sim_path, filename, opts, pars, paths)

    inquire(file = trim(paths%out_fold), exist = overwriting)
    if (overwriting) then
        call logw('The specified output directory ("'//trim(paths%out_fold)//'") already exists and will be overwritten.')
        if (.not. arg%reckless) then
            call wait_for_input()
            call logi('Replacing output directory: '//trim(paths%out_fold))
        end if
    else
        call logi('Creating output directory: '//trim(paths%out_fold))
    end if
    if (os == "Windows" .or. os == 'W') then
        call execute_command_line('rmdir /s /q "' // trim(paths%out_fold) // '"') ! Windows
        call execute_command_line('mkdir ' //paths%out_fold)                      ! Windows
    else
        call execute_command_line('rm -rf "' // trim(paths%out_fold) // '"') ! Linux/macOS
        call execute_command_line('mkdir -p ' //paths%out_fold)              ! Linux/macOS
    end if
end subroutine read_user_options

! Adapted from IdrAgra v2 (subroutine read_sim_parameters).
subroutine read_settings_file(sim_path, filename, opt, par, pth)
    character(len=*), intent(in) :: sim_path, filename
    type(simulation_options), intent(out) :: opt
    type(parameters), intent(out) :: par
    type(file_paths), intent(out) :: pth

    character(len=512) :: line, full_path
    character(len=256) :: val, comment
    character(len=64) :: label, main_folder_name
    character(len=10) :: date_string, irr_start_string, irr_end_string
    integer :: ios, line_n = 0, unit, n_contr_cells

    paths%wd = sim_path ! todo: can this be moved earlier in the code?
    irr_start_string = ''
    irr_end_string = ''

    ! Gets the name of the simulation fodler and set it as the project's name
    call get_work_folder_name(paths%wd, main_folder_name)
    if (trim(opts%proj_name) == '') opts%proj_name = main_folder_name

    ! Opens idragra_parameters.txt (or equivalent file)
    full_path = trim(paths%wd)//trim(delimiter)//"Input"//trim(delimiter)//trim(filename)
    open(newunit=unit, file=full_path, status="old", action="read", iostat=ios)
    if (ios /= 0 ) then
        call loge('Cannot open the parameters file ("'//trim(full_path)//'"). The file likely does not exist.')
        call pause_and_stop
    end if

    do while (ios == 0)
        read(unit, '(A)', iostat=ios) line ! Each line is structured as "label = value # comment"
        if (ios /= 0) exit
        line_n = line_n + 1

        call parse_input_line(line, label, val, comment)
        label = trim(adjustl(label))
        val = trim(adjustl(val))
        if (label == '' .or. val == '') cycle

        select case (label)

            ! ########## Options ##########
            case('mode')
                call logw('Ignoring obsolete setting "mode" at line '//trim(itoa(line_n))// &
                        & ' in '//trim(filename)//'. Irrigation is controlled by the decision table.')
            case('needs_modflow_sim', 'use_modflow', 'use_modflow_sim')
                call assign_value(val, opt%needs_modflow_sim)
            case('use_measured_wtable')
                call assign_value(val, opt%wtable_is_measured)
            case('use_water_availability', 'use_availability', 'use_distribution_network', 'use_distrib_network')
                call assign_value(val, opt%use_water_availability)
            case('use_irrigation_turns', 'use_irr_turns', 'use_turns', 'use_turn')
                call assign_value(val, opt%use_irrigation_turns)
            case('iu_flow_only_in_turn', 'water_enters_iu_only_in_turn', 'gate_iu_flow_by_turn', 'turns_gate_iu_flow')
                call assign_value(val, opt%iu_flow_only_in_turn)
            case('startdate', 'start_date')
                date_string = trim(val)
                opt%start_date = parse_date(date_string)
            case('enddate', 'end_date')
                date_string = trim(val)
                opt%end_date = parse_date(date_string)
            case('startirrseason', 'irr_season_start')
                irr_start_string = trim(val)
            case('endirrseason', 'irr_season_end')
                irr_end_string = trim(val)
            case('controlcells', 'control_cells')
                call count_string_elements(val, n_contr_cells)
                allocate(opt%control_cells(n_contr_cells))
                read (val, *, iostat=ios) opt%control_cells
            case('simulate_control_cells_only', 'control_cells_only')
                call assign_value(val, opt%simulate_control_cells_only)
            case('projectname', 'project_name')
                read(val, *, iostat=ios) opt%proj_name
            case('csvseparator', 'csv_separator')
                opt%separator = val(1:1) ! <-- safer option for a single character
            case('timestep', 'time_step')
                call parse_output_timestep_setting(val, opt, filename, line_n)
            case('print_spatial_et0', 'print_et0')
                call assign_value(val, opt%print_spatial_et0)
            case('print_spatial_irrigation', 'print_irrigation')
                call assign_value(val, opt%print_spatial_irrigation)
            case('print_spatial_transpiration_actual', 'print_transp_act', 'print_actual_transpiration')
                call assign_value(val, opt%print_spatial_transpiration_actual)
            case('print_spatial_transpiration_potential', 'print_transp_pot', 'print_potential_transpiration')
                call assign_value(val, opt%print_spatial_transpiration_potential)
            case('print_spatial_evaporation', 'print_evap')
                call assign_value(val, opt%print_spatial_evaporation)
            case('needswarmup', 'needs_warmup')
                call assign_value(val, opt%needs_warmup)
            case('warmupyears', 'warmup_years')
                if (.not. opt%needs_warmup) cycle ! keeps warmup_years = 0
                call assign_value(val, opt%warmup_years)
            case('printwarmup', 'print_warmup')
                call assign_value(val, opt%print_warmup)
            case('fixedcanopyres', 'fixed_canopy_res', 'canopy_res_is_fixed', 'is_canopy_res_fixed')
                call assign_value(val, opt%is_canopy_res_fixed)
            case('use_weighted_k')
                call assign_value(val, opt%use_weighted_k)
            case('use_preferential_flow', 'enable_preferential_flow')
                call assign_value(val, opt%use_preferential_flow)

            ! ########## Parameters ##########)
            case('maxiterations', 'max_iterations')
                call assign_value(val, par%n_iterations)
            case('iterationsconverg', 'iterations_converg')
                call assign_value(val, par%h_converg)
            case('forecastdays', 'forecast_days')
                call assign_value(val, par%fc_days)
            case('kc_min', 'k_cmin', 'kcmin', 'k_c_min')
                call assign_value(val, par%kc_min)
            case('significantrain', 'significant_rain')
                call assign_value(val, par%signif_rain)
            case('canopyresistance', 'canopy_resistance', 'canopy_res', 'canopy_res_fixed')
                call assign_value(val, par%canopy_res_fixd)
            case('max_hour_splits', 'max_hr_splits', 'max_time_splits', 'max_timestep_splits', 'max_hour_halvings')
                call assign_value(val, par%max_hr_splits)
            case('max_line_search_attempts', 'max_damping_attempts', 'line_search_attempts', 'damping_attempts')
                call assign_value(val, par%max_line_search_attempts)
            case('max_pond_height', 'h_pond_max', 'h_max_pond', 'h_pond_threshold', 'weir_height', 'h_weir', 'h_pond_weir')
                call assign_value(val, par%h_pond_max)
            case('pond_excess_half_life_hr', 'pond_excess_half_life', 'pond_half_life')
                call assign_value(val, par%pond_excess_half_life)
            case('pond_drain_slope_factor', 'pond_slope_drain_factor', 'pond_outlet_slope_factor', 'pond_drain_slope')
                call assign_value(val, par%pond_drain_slope_factor)
            case('preferential_flow_max_rate', 'preferential_max_intake_rate', 'pf_max_rate')
                call assign_value(val, par%pf_max_rate)
            case('preferential_flow_pond_threshold', 'preferential_pond_threshold', 'pf_pond_threshold')
                call assign_value(val, par%pf_pond_threshold)
            case('preferential_flow_profile_bypass_fraction', 'pf_bypass_fraction', 'pf_profile_bypass_fraction')
                call assign_value(val, par%pf_bypass_fraction)
            case('mualem_l', 'mualeml', 'conductivity_l', 'pore_connectivity_l', 'l')
                call assign_value(val, par%mualem_l)
            case('psi_relax', 'psi_relaxation', 'picard_relax', 'pressure_relax')
                call assign_value(val, par%psi_relax)
            case('psi_sat_smoothing_mm', 'sat_smoothing_mm', 'saturation_smoothing_mm', 'vg_smoothing_mm', 'psi_sat_smoothing')
                call assign_value(val, par%psi_sat_smoothing_mm)

            ! ########## Paths ##########
            case('outputpath', 'output_path')
                read(val, *, iostat=ios) pth%out_fold
                pth%out_fold = replace_str(pth%out_fold, "\\", delimiter)
            case('soilpath', 'soil_path')
                read(val, *, iostat=ios) pth%soil_fold
                pth%soil_fold = replace_str(pth%soil_fold, "\\", delimiter)
            case('croppath', 'cropspath', 'crop_path', 'crops_path')
                read(val, *, iostat=ios) pth%crop_fold
                pth%crop_fold = replace_str(pth%crop_fold, "\\", delimiter)
            case('irrigationmethodspath', 'irrmethodspath', 'irrigation_methods_path', 'irr_methods_path')
                read(val, *, iostat=ios) pth%irr_methods_fold
                pth%irr_methods_fold = replace_str(pth%irr_methods_fold, "\\", delimiter)
            case('distributionnetworkpath', 'networkpath', 'distribnetworkpath', 'distrib_network_path', &
               & 'irrigationnetworkpath', 'irrigation_network_path', 'distribution_network_path')
                read(val, *, iostat=ios) pth%irr_network_fold
                pth%irr_network_fold = replace_str(pth%irr_network_fold, "\\", delimiter)
            case('irrigationturnspath', 'irrturnspath', 'turnspath', 'irrigation_turns_path', 'irr_turns_path', &
               & 'unitspath', 'irrigationunitspath', 'irrigation_units_path')
                read(val, *, iostat=ios) pth%irr_turns_fold
                pth%irr_turns_fold = replace_str(pth%irr_turns_fold, "\\", delimiter)
            case('landusepath', 'landuse_path')
                read(val, *, iostat=ios) pth%land_fold
                pth%land_fold = replace_str(pth%land_fold, "\\", delimiter)
            case('weatherpath', 'weather_path')
                read(val, *, iostat=ios) pth%weath_fold
                pth%weath_fold = replace_str(pth%weath_fold, "\\", delimiter)
            case('soildb', 'soil_db')
                read(val, *, iostat=ios) pth%soil_db
            case('landdb', 'land_db')
                read(val, *, iostat=ios) pth%land_db
            case('cellinfo', 'cell_info')
                read(val, *, iostat=ios) pth%cell_info
                pth%cell_info = replace_str(pth%cell_info, "\\", delimiter)
            case('maxhumidity', 'max_hum')
                read(val, *, iostat=ios) pth%hum_max
            case('minhumidity', 'min_hum')
                read(val, *, iostat=ios) pth%hum_min
            case('radiation', 'rad')
                read(val, *, iostat=ios) pth%rad
            case('rain')
                read(val, *, iostat=ios) pth%rain
            case('maxtemperature', 'max_temp')
                read(val, *, iostat=ios) pth%temp_max
            case('mintemperature', 'min_temp')
                read(val, *, iostat=ios) pth%temp_min
            case('windspeed', 'wind', 'wind_speed')
                read(val, *, iostat=ios) pth%wind
            case('nocrop', 'no_crop')
                read(val, *, iostat=ios) pth%no_crop
            case('initconditionfile', 'init_condition_file')
                read(val, *, iostat=ios) pth%init_condition
            case('co2concfile', 'co2_conc_file', 'co2_conc')
                read(val, *, iostat=ios) pth%co2_conc
            case('decisiontables', 'decision_tables', 'decision_table')
                read(val, *, iostat=ios) pth%dtbls
                pth%dtbls = replace_str(pth%dtbls, "\\", delimiter)
            case('wtable_path', 'wtablepath')
                read(val, *, iostat=ios) pth%wtab_fold
                pth%wtab_fold = replace_str(pth%wtab_fold, "\\", delimiter)
            case('wtable_file', 'wtablefile')
                read(val, *, iostat=ios) pth%wtable
            case default
                call warn_ignored_setting(label, line_n, filename)
        end select
    end do
    close(unit)

    call set_irrigation_season_options(opt, irr_start_string, irr_end_string)

    if (.not. allocated(opt%control_cells)) allocate(opt%control_cells(0))

    if (par%psi_sat_smoothing_mm < 0._rk) then
        call loge('psi_sat_smoothing_mm must be >= 0 because it is stored as a suction magnitude in mm.')
        call pause_and_stop
    end if
    if (par%pond_excess_half_life <= 0._rk) then
        call loge('pond_excess_half_life_hr must be > 0.')
        call pause_and_stop
    end if
    if (par%pond_drain_slope_factor < 0._rk) then
        call loge('pond_drain_slope_factor must be >= 0.')
        call pause_and_stop
    end if
    if (par%pf_max_rate < 0._rk) then
        call loge('preferential_flow_max_rate must be >= 0.')
        call pause_and_stop
    end if
    if (par%pf_pond_threshold < 0._rk) then
        call loge('preferential_flow_pond_threshold must be >= 0.')
        call pause_and_stop
    end if
    if (par%pf_bypass_fraction < 0._rk .or. &
      & par%pf_bypass_fraction > 1._rk) then
        call loge('preferential_flow_profile_bypass_fraction must be between 0 and 1.')
        call pause_and_stop
    end if
    if (par%max_line_search_attempts < 1 .or. par%max_line_search_attempts > 8) then
        call loge('max_line_search_attempts must be between 1 and 8.')
        call pause_and_stop
    end if
end subroutine read_settings_file

subroutine parse_output_timestep_setting(val, opt, filename, line_n)
    character(len=*), intent(in) :: val, filename
    type(simulation_options), intent(inout) :: opt
    integer, intent(in) :: line_n

    character(len=32) :: step_text
    integer :: ios, n_days

    step_text = ''
    read(val, *, iostat=ios) step_text
    if (ios /= 0) step_text = trim(adjustl(val))
    step_text = lower_case(trim(adjustl(step_text)))

    select case (trim(step_text))
        case('daily')
            opt%time_step = 'daily'
            opt%output_every_days = 1
        case('weekly')
            opt%time_step = 'weekly'
            opt%output_every_days = 7
        case('monthly')
            opt%time_step = 'monthly'
            opt%output_every_days = 0
        case('yearly')
            opt%time_step = 'yearly'
            opt%output_every_days = 0
        case default
            n_days = parse_day_interval(step_text)
            if (n_days > 0) then
                opt%time_step = 'custom'
                opt%output_every_days = n_days
            else
                call loge('Unrecognized TimeStep setting "'//trim(step_text)//'" at line '//trim(itoa(line_n))// &
                        & ' in '//trim(filename)//'. Valid values are daily, weekly, monthly, yearly, or a day interval like 10d.')
                call pause_and_stop
            end if
    end select
end subroutine parse_output_timestep_setting

pure function parse_day_interval(step_text) result(n_days)
    character(len=*), intent(in) :: step_text
    integer :: n_days

    integer :: i, first_suffix
    character(len=16) :: suffix

    n_days = 0
    first_suffix = 0
    do i = 1, len_trim(step_text)
        if (step_text(i:i) >= '0' .and. step_text(i:i) <= '9') then
            if (first_suffix > 0) then
                n_days = 0
                return
            end if
            n_days = n_days * 10 + iachar(step_text(i:i)) - iachar('0')
        else
            first_suffix = i
            exit
        end if
    end do

    if (n_days < 1) return
    if (first_suffix == 0) return

    suffix = trim(adjustl(step_text(first_suffix:)))
    if (suffix /= 'd' .and. suffix /= 'day' .and. suffix /= 'days') n_days = 0
end function parse_day_interval

subroutine set_irrigation_season_options(opt, irr_start_string, irr_end_string)
    type(simulation_options), intent(inout) :: opt
    character(len=*), intent(in) :: irr_start_string, irr_end_string

    logical :: irr_start_is_recurring, irr_end_is_recurring

    irr_start_is_recurring = is_date_string_yearless(irr_start_string)
    irr_end_is_recurring = is_date_string_yearless(irr_end_string)

    if (irr_start_is_recurring .neqv. irr_end_is_recurring) then
        call loge('StartIrrSeason and EndIrrSeason must both be absolute dates (yyyy-mm-dd) or both be recurring dates '//&
                & '(****-mm-dd or mm-dd).')
        call pause_and_stop
    end if

    opt%irr_season_is_recurring = irr_start_is_recurring
    opt%irr_s_start = parse_season_date(irr_start_string, opt%start_date%year)
    opt%irr_s_end = parse_season_date(irr_end_string, opt%start_date%year)

    if (.not. opt%irr_season_is_recurring .and. date_to_ordinal(opt%irr_s_end) < date_to_ordinal(opt%irr_s_start)) then
        call loge('EndIrrSeason must not be earlier than StartIrrSeason when full yyyy-mm-dd dates are used. '//&
                & 'Use ****-mm-dd or mm-dd for recurring seasons that cross New Year.')
        call pause_and_stop
    end if
end subroutine set_irrigation_season_options

subroutine warn_ignored_setting(label, line_n, filename)
    character(len=*), intent(in) :: label, filename
    integer, intent(in) :: line_n

    select case (label)
        case('smart_timestep_refine')
            call logw('Ignoring obsolete setting "'//trim(label)//'" at line '//trim(itoa(line_n))// &
                    ' in '//trim(filename)//'. The old predictive timestep-refinement path has been removed.')
        case default
            call logw('Ignoring unrecognized setting "'//trim(label)//'" at line '//trim(itoa(line_n))// &
                    ' in '//trim(filename)//'.')
    end select
end subroutine warn_ignored_setting

! While this would fit well in mod_utility, it needs access to opts%control_cells
function is_control_cell(cell_id) result(is_control)
    integer, intent(in) :: cell_id
    logical :: is_control

    if (any(opts%control_cells == cell_id)) then
        is_control = .true.
    else
        is_control = .false.
    end if
end function is_control_cell

end module mod_settings
