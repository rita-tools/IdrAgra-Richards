module mod_interop_loop
use iso_c_binding, only: c_int, c_double, c_ptr, c_associated, c_f_pointer
use mod_settings, only: opts, arg
use mod_spacetime, only: get_date_string, update_doy
use mod_solve_balance, only: reset_timestep_usage_counters
use mod_utility, only: rk, itop, itoa, pause_and_stop, no_value
use mod_output, only: write_balance, write_control_cell_pheno, write_control_cell_moisture
use mod_logger, only: logi
use mod_loop, only: run_one_cell
use mod_interop_init, only: w_ts,    & ! weather time series, containing all weather data for the simulation period
                          & c_ts,    & ! crop time series, containing phenological data for the simulation period (updated daily)
                          & wtab_ts, & ! water table time series, containing water table depth data for the simulation period (if read in input)
                          & soil,    & ! current soil status
                          & cell       ! cell information (basic info + ids to look up databases)
implicit none
private
public :: run_one_day, get_results, start_loop

logical :: warming_up
real(rk), parameter :: default_wtable_z = 9999._rk ! [m] effectively absent water table, but still safe to convert to mm
real(rk), allocatable :: h_irr_day(:)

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
    call reset_timestep_usage_counters()

    if (allocated(h_irr_day)) deallocate(h_irr_day)

    allocate(h_irr_day(opts%tot_cells))

    doy = opts%start_date%doy
    year = opts%start_date%year

end subroutine start_loop

subroutine run_one_day(doy, year, tot_cells, wtable_modflow) bind(c, name = "run_one_day")
    integer(c_int), intent(inout) :: doy, year
    integer(c_int), value :: tot_cells ! Passed because wtable_modflow must have an explicit size (standard c interop)
    real(rk), intent(in) :: wtable_modflow(tot_cells)

    integer :: warmup_year = 0, d = 1, c
    character(len=10) :: date

    if (opts%needs_modflow_sim) then
        cell(:)%wtable_z = wtable_modflow(:)
    else if (opts%wtable_is_measured) then
        cell(:)%wtable_z = wtab_ts(:, d)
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
        call reset_timestep_usage_counters()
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

    cell_by_cell: do c = 1, opts%tot_cells
        call run_one_cell(c, d, doy, date, w_ts, c_ts, soil, cell, h_irr_day)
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
    call write_control_cell_pheno(d, date, c_ts, w_ts%et0(:, d))
    call write_control_cell_moisture(d, date, soil(:))
end subroutine pass_outputs

subroutine get_results(tot_cells, p_mask, p_h_irr, p_h_perc, p_h_t, p_h_e) bind(C, name="get_results")
    integer(c_int), value :: tot_cells                                 ! by value input
    type(c_ptr),  value   :: p_mask                                    ! -> int(c_int)[tot_cells] or NULL
    type(c_ptr),  value   :: p_h_irr, p_h_perc, p_h_t, p_h_e           ! -> double[tot_cells] or NULL

    integer(c_int), pointer :: mask(:) => null()
    real(c_double), pointer :: h_irr(:) => null(), h_perc(:) => null(), h_t(:) => null(), h_e(:) => null()

    integer :: c, last_lyr, l
    logical :: return_c

    if (c_associated(p_mask))    call c_f_pointer(p_mask,  mask,   [tot_cells])
    if (c_associated(p_h_irr))   call c_f_pointer(p_h_irr, h_irr,  [tot_cells])
    if (c_associated(p_h_perc))  call c_f_pointer(p_h_perc,h_perc, [tot_cells])
    if (c_associated(p_h_t))     call c_f_pointer(p_h_t,   h_t,    [tot_cells])
    if (c_associated(p_h_e))     call c_f_pointer(p_h_e,   h_e,    [tot_cells])

    ! Initialize to sentinel (optional)
    if (associated(h_irr))  h_irr  = no_value
    if (associated(h_perc)) h_perc = no_value
    if (associated(h_t))    h_t    = no_value
    if (associated(h_e))    h_e    = no_value

    do c = 1, tot_cells
        return_c = .true.
        last_lyr = size(soil(c)%lyr(:), dim=1) ! todo: if water table is simulated, this should be adjusted to the last non-fully-submerged layer
        if (associated(mask)) return_c = (mask(c) /= 0_c_int)

        if (return_c) then
        if (associated(h_irr))  h_irr(c)  = h_irr_day(c)
        if (associated(h_perc)) h_perc(c) = sum(soil(c)%lyr(last_lyr)%h_perc_24(:))
        if (associated(h_t))    h_t(c)    = sum([ ( sum(soil(c)%lyr(l)%h_t_24), l=1, size(soil(c)%lyr) ) ])
        if (associated(h_e))    h_e(c)    = sum(soil(c)%h_e_24)

        end if
    end do
end subroutine
end module mod_interop_loop
