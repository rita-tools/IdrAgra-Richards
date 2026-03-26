module mod_interop_loop
use iso_c_binding, only: c_int, c_double, c_ptr, c_associated, c_f_pointer
use iso_fortran_env, only: output_unit
use mod_cell, only: cell_information
use mod_settings, only: opts, pars, arg
use mod_crop, only: crop_time_series, update_crop_status
use mod_weather, only: weather_time_series, calc_forecast_rain
use mod_spacetime, only: get_date_string, update_doy, get_daylight_hrs
use mod_solve_balance, only: solve_cell_balance
use mod_utility, only: rk, itop, itoa, pause_and_stop, no_value
use mod_output, only: write_balance, write_control_cell_pheno, write_control_cell_moisture
use mod_databases, only: land_db, soil_db
use mod_decision_tables, only: fetch_dtbls_arguments, update_dtbls_argument
use mod_irrigation, only: calc_daily_irrigation
use mod_et, only: distribute_et
use mod_logger, only: logi, logw, loge
use mod_interop_init, only: w_ts, & ! weather time series, containing all weather data for the simulation period
                          & c_ts, & ! crop time series, containing phenological data for the simulation period (updated daily)
                          & wtab_ts, & ! water table time series, containing water table depth data for the simulation period (if read in input)
                          & soil, & ! current soil status
                          & cell    ! cell information (basic info + ids to look up databases)
use iso_c_binding
implicit none
private
public :: run_one_day, get_results, start_loop

logical :: warming_up
real(rk), parameter :: default_wtable_z = 9999._rk ! [m] effectively absent water table, but still safe to convert to mm
real(rk), allocatable :: h_irr_day(:)
real(rk), allocatable :: temp_max(:), temp_min(:), wind(:), hum_min(:), et0(:), h_rain(:)
real(rk), allocatable :: gdd_prev(:)
integer, allocatable :: crop_id_prev_day(:)
real(rk), allocatable :: dtbl_args(:)

contains

subroutine start_loop(doy, year) bind(c, name = "start_loop")
    integer(c_int), intent(out) :: doy, year

    if (opts%needs_warmup) then
        warming_up = .true.
        print *, "-----------------------------------------------------------------------"
        print *, "                       Running warmup period...                        "
        print *, "-----------------------------------------------------------------------"
    else
        warming_up = .false.
    end if

    if (allocated(h_irr_day)) deallocate(h_irr_day)
    if (allocated(temp_max)) deallocate(temp_max)
    if (allocated(temp_min)) deallocate(temp_min)
    if (allocated(wind)) deallocate(wind)
    if (allocated(hum_min)) deallocate(hum_min)
    if (allocated(et0)) deallocate(et0)
    if (allocated(h_rain)) deallocate(h_rain)
    if (allocated(gdd_prev)) deallocate(gdd_prev)
    if (allocated(crop_id_prev_day)) deallocate(crop_id_prev_day)
    if (allocated(dtbl_args)) deallocate(dtbl_args)

    allocate(h_irr_day(opts%tot_cells))
    allocate(temp_max(opts%tot_cells), temp_min(opts%tot_cells))
    allocate(wind(opts%tot_cells), hum_min(opts%tot_cells))
    allocate(et0(opts%tot_cells), h_rain(opts%tot_cells))
    allocate(gdd_prev(opts%tot_cells), crop_id_prev_day(opts%tot_cells))
    allocate(dtbl_args(opts%dtbls_col_n))

    doy = opts%start_date%doy
    year = opts%start_date%year

end subroutine start_loop

subroutine run_one_day(doy, year, tot_cells, wtable_modflow) bind(c, name = "run_one_day")
    integer(c_int), intent(inout) :: doy, year
    integer(c_int), value :: tot_cells ! Passed because wtable_modflow must have an explicit size (standard c interop)
    real(rk), intent(in) :: wtable_modflow(tot_cells)

    integer :: warmup_year = 0, d = 1, c
    real(rk) :: h_forecast, kc_max, p_raw, temp_avg, dlh
    character(len=10) :: date

    if (opts%needs_modflow_sim) then
        cell(:)%wtable_z = wtable_modflow(:)
    else if (opts%wtable_is_measured) then
        cell(:)%wtable_z = wtab_ts(d, :)
    else
        cell(:)%wtable_z = default_wtable_z
    end if

    if (warming_up .and. d > opts%warmup_days) then
        warming_up = .false.
        print *, ""
        print *, "-----------------------------------------------------------------------"
        print *, "            Warmup period ended. Starting simulation loop.             "
        print *, "             From now on, output files will be generated.              "
        print *, "-----------------------------------------------------------------------"
        doy = opts%start_date%doy
        year = opts%start_date%year
    end if

    if (doy == 1) then
        print *, "" ! blank line for clarity
        if (warming_up) then
            warmup_year = warmup_year + 1
            call logi("Simulating warmup year"//itop(year)//"["//itoa(warmup_year)//"/"//itoa(opts%warmup_years)//"]...")
        else
            call logi("Simulating year "//itoa(year)//"...")
        end if
    end if
    if (arg%verbose) call logi("Simulating day "//itoa(doy)//"...")

    date = get_date_string(year, doy)

    ! Copy a few arrays to make access easier: (day,cell) is not ideal for performance here.
    ! todo: eventually refactor everything to be (cell,day), so we can avoid this step.
    temp_max(:) = w_ts%temp_max(d, :)
    temp_min(:) = w_ts%temp_min(d, :)
    wind(:) = w_ts%wind(d, :)
    hum_min(:) = w_ts%hum_min(d, :)
    et0(:) = w_ts%et0(d, :)
    h_rain(:) = w_ts%h_rain(d, :)
    gdd_prev(:) = c_ts%gdd(d-1, :)
    crop_id_prev_day(:) = c_ts%id(d-1, :)

    cell_by_cell: do c = 1, opts%tot_cells

        temp_avg = 0.5 * (temp_max(c) + temp_min(c))
        dlh = get_daylight_hrs(doy, cell(c)%latitude)

        ! Calculates forecast rain
        call calc_forecast_rain(w_ts%h_rain(:,c), pars%fc_days, d, opts%sim_length, h_forecast)

        ! Stores decision table arguments for the current cell (c) on the current day (d) in dtbl_args
        call fetch_dtbls_arguments(doy, gdd_prev(c), soil(c)%h_pond, soil(c)%lyr(1)%h, h_forecast, &
                                  & no_value, temp_avg, cell(c)%irr_method, crop_id_prev_day(c), dtbl_args)

        ! Updates crop phenology and variables for the current cell (c) on the current day (d), updating c_ts
        call update_crop_status(temp_max(c), temp_min(c), dlh, dtbl_args, date, c,                  &
                               & d, cell(c)%soil_id, cell(c)%landuse_id, doy, c_ts, cell(c)%wtable_z)
        call update_dtbls_argument(dtbl_args, opts%dtbls_col_idx%crop_id, c_ts%id(d,c)) ! decision tables now have the updated crop id

        ! Uses the updated root length to get the exploration fraction and transpiration demand for each soil layer
        call distribute_et(c_ts%root_z(d,c), c_ts%id(d,c), cell(c)%soil_id, date, c, soil(c)%lyr, soil(c)%t_average)
        call update_dtbls_argument(dtbl_args, opts%dtbls_col_idx%t_soil_weighted, soil(c)%t_average) ! t_average is only known after distribute_et is run

        ! Calculates daily irrigation demand for the current cell (c) on the current day (d). While at it, obtains some variables that are needed in solve_cell_balance() (p_raw, kc_max, fe)
        call calc_daily_irrigation(wind(c), hum_min(c), et0(c),                                             &!<-- weather
                                  & c_ts%id(d,c), c_ts%height(d,c), c_ts%kc_b(d,c),                        &!<-- crop
                                  & cell(c)%soil_id, soil(c)%lyr(:)%et_frac, soil(c)%lyr(:)%h,            &!<-- soil
                                  & soil(c)%lyr(:)%k_expl, soil(c)%fw,                                     &!<-- soil
                                  & opts%sim_mode, cell(c)%irr_method, date, c, dtbl_args, soil(c)%h_pond, &!<-- misc.
                                  & h_irr_day(c), kc_max, p_raw, soil(c)%fe                                )!<-- outputs

        ! Solves the balance for the current cell (c) on the current day (d)
        call solve_cell_balance(h_rain(c), et0(c), dlh,                                                               &!<-- weather
                               & c_ts%id(d,c), c_ts%kc_b(d,c), c_ts%lai(d,c), c_ts%cn_pheno(d,c), c_ts%root_z(d,c), &!<-- crop
                               & cell(c)%soil_id, soil(c)%h_pond, soil(c)%fw, soil(c)%fe, soil(c)%lyr,              &!<-- soil
                               & soil(c)%h_e_24, soil(c)%h_inf_24, soil(c)%h_runoff, soil(c)%h_intercept,          &!<-- fluxes
                               & cell(c)%slope, cell(c)%irr_method, cell(c)%area_m2, cell(c)%wtable_z,              &!<-- cell info
                               & h_irr_day(c), date, c, kc_max, p_raw, dtbl_args                                    )!<-- misc.

    end do cell_by_cell

    ! Saves outputs for the current day
    if (.not. warming_up .or. opts%print_warmup) call pass_outputs(d, date, cell(:)%soil_id)

    d = d + 1
    call update_doy(doy, year, warming_up)
end subroutine run_one_day

! Acts as a link between the simulation loop and the output module.
subroutine pass_outputs(d, date, soil_id)
    integer, intent(in) :: d, soil_id(:)
    character(len=10), intent(in) :: date

    ! todo: implement time-steps. Possibly a system with "save" variables to store cumulative daily values to print monthly or yearly
    if (trim(opts%time_step) /= "daily") then
        print *, "Currently, v3 only supports daily time steps for output. Please change the time step in idragra_parameters.txt"
        call pause_and_stop
    end if

    call write_balance(d, date, soil(:), w_ts, h_irr_day, soil_id)
    call write_control_cell_pheno(d, date, c_ts)
    call write_control_cell_moisture(d, date, soil(:))
end subroutine pass_outputs

subroutine get_results(tot_cells, p_mask, p_h_irr, p_h_perc, p_h_t, p_h_e, p_h_capr) bind(C, name="get_results")
    integer(c_int), value :: tot_cells                                 ! by value input
    type(c_ptr),  value   :: p_mask                                    ! -> int(c_int)[tot_cells] or NULL
    type(c_ptr),  value   :: p_h_irr, p_h_perc, p_h_t, p_h_e, p_h_capr ! -> double[tot_cells] or NULL

    integer(c_int), pointer :: mask(:) => null()
    real(c_double), pointer :: h_irr(:) => null(), h_perc(:) => null(), h_t(:) => null(), h_e(:) => null(), h_capr(:) => null()

    integer :: c, last_lyr, l
    logical :: return_c

    if (c_associated(p_mask))    call c_f_pointer(p_mask,  mask,   [tot_cells])
    if (c_associated(p_h_irr))   call c_f_pointer(p_h_irr, h_irr,  [tot_cells])
    if (c_associated(p_h_perc))  call c_f_pointer(p_h_perc,h_perc, [tot_cells])
    if (c_associated(p_h_t))     call c_f_pointer(p_h_t,   h_t,    [tot_cells])
    if (c_associated(p_h_e))     call c_f_pointer(p_h_e,   h_e,    [tot_cells])
    if (c_associated(p_h_capr))  call c_f_pointer(p_h_capr,h_capr, [tot_cells])

    ! Initialize to sentinel (optional)
    if (associated(h_irr))  h_irr  = no_value
    if (associated(h_perc)) h_perc = no_value
    if (associated(h_t))    h_t    = no_value
    if (associated(h_e))    h_e    = no_value
    if (associated(h_capr)) h_capr = no_value

    do c = 1, tot_cells
        return_c = .true.
        last_lyr = size(soil(c)%lyr(:), dim=1) ! todo: if water table is simulated, this should be adjusted to the last non-fully-submerged layer
        if (associated(mask)) return_c = (mask(c) /= 0_c_int)

        if (return_c) then
        if (associated(h_irr))  h_irr(c)  = h_irr_day(c)
        if (associated(h_perc)) h_perc(c) = sum(soil(c)%lyr(last_lyr)%h_perc_24(:))
        if (associated(h_t))    h_t(c)    = sum([ ( sum(soil(c)%lyr(l)%h_t_24), l=1, size(soil(c)%lyr) ) ])
        if (associated(h_e))    h_e(c)    = sum(soil(c)%h_e_24)
        if (associated(h_capr)) h_capr(c) = sum([ ( sum(soil(c)%lyr(l)%h_capil_24), l=1, size(soil(c)%lyr) ) ])

        end if
    end do
end subroutine
end module mod_interop_loop
