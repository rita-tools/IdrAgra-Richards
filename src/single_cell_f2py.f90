module single_cell_f2py
use globals_f2py, only: pars, opts
use mod_crop, only: update_crop_status
use mod_weather, only: calc_forecast_rain
use mod_spacetime, only: get_date_string
use mod_solve_balance, only: solve_cell_balance
use mod_utility, only: rk, no_value
use mod_decision_tables, only: fetch_dtbls_arguments, update_dtbls_argument
use mod_irrigation, only: calc_daily_irrigation
use mod_et, only: distribute_et
use mod_logger, only: loge
implicit none
private
public :: run_one_cell_one_day

type soil_layer_status
    real(rk) :: h_                        ! current water content in the layer (mm)
    real(rk) :: k_expl                    ! fraction of the layer's thickness that is explored by roots
    real(rk) :: et_frac                   ! fraction of the total ET0 for the day that should be extracted from this layer
    real(rk), dimension(24) :: h_t_24     ! transpiration out of the layer in the last 24 hours ! todo: eventually move all fluxes (h_t, h_e, h_inf, h_perc, h_capil, h_runoff) somewhere else
    real(rk), dimension(24) :: h_perc_24  ! percolation out of the layer in the last 24 hours
    real(rk), dimension(24) :: h_capil_24 ! layer's capillary uptake in the last 24 hours
end type

contains

subroutine run_one_cell_one_day(temp_max, temp_min, wind, hum_min, et0, h_rain, h_forecast,            &!<-- weather
                               & gdd, is_growing, crop_id, root_z, height, kc_b, lai, cn_pheno,        &!<-- crop
                               & soil_id, landuse_id, latitude, slope, irr_method, cell_id,            &!<-- cell info
                               & h_pond, h_lyr, fw, fe,                                                &!<-- soil
                               & h_e_24, h_inf_24, h_runoff, h_irr, h_t_24, h_perc_24, h_capil_24,     &!<-- fluxes
                               & d, doy, year                                                          )!<-- time info

    integer, intent(in)     :: cell_id, d, soil_id, landuse_id, irr_method, doy, year
    real(rk), intent(in)    :: latitude, slope

    real(rk), intent(in)    :: temp_max(:), temp_min(:), wind(:), hum_min(:), et0(:), h_rain(:), h_forecast

    integer, intent(inout)  :: crop_id(:)
    real(rk), intent(inout) :: gdd(:), root_z(:), height(:), kc_b(:), lai(:), cn_pheno(:)
    logical, intent(inout)  :: is_growing(:)

    real(rk), intent(inout) :: h_pond, h_lyr(:), fw, fe

    real(rk), intent(inout) :: h_e_24(24), h_inf_24(24), h_t_24(:,24), h_perc_24(:,24), h_capil_24(:,24)
    real(rk), intent(out)   :: h_runoff, h_irr,


    real(rk), allocatable :: dtbls_args(:)
    character(len=10) :: date
    real(rk) :: kc_max, p_raw, temp_avg, t_rootzone
    type(soil_layer_status), allocatable :: lyr(:)


    temp_avg = 0.5 * (temp_max(d) + temp_min(d))
    date = get_date_string(year, doy)
    lyr = rebuild_lyr_type(h_lyr, h_capil_24, h_perc_24, h_t_24, lyr)

    ! Calculates forecast rain
    call calc_forecast_rain(h_rain(:), pars%fc_days, d, opts%sim_length, h_forecast)

    ! Stores decision table arguments for the current cell on the current day (d) in dtbls_args
    call fetch_dtbls_arguments(doy, gdd(d-1), h_pond, lyr(1)%h_, h_forecast, no_value, temp_avg, irr_method, dtbls_args)

    ! Updates crop phenology and variables for the current cell on the current day (d), updating c_ts
    call update_crop_status(temp_max(d), temp_min(d), latitude, dtbls_args, date, cell_id, d, soil_id, landuse_id, &
                           & is_growing(d), crop_id(d), root_z(d), height(d), kc_b(d), lai(d), cn_pheno(d)              )
    ! Uses the updated root length to get the exploration fraction and transpiration demand for each soil layer
    call distribute_et(root_z(d), crop_id(d), soil_id, date, cell_id, lyr, t_rootzone)
    call update_dtbls_argument(dtbls_args, opts%dtbls_col_idx%t_soil_weighted, t_rootzone) ! t_average is only known after distribute_et is run

    ! Calculates daily irrigation demand for the current cell on the current day (d). 
    ! While at it, obtains some variables that are needed in solve_cell_balance() (p_raw, kc_max, fe)
    call calc_daily_irrigation(wind(d), hum_min(d), et0(d),                                   &!<-- weather
                              & is_growing(d), crop_id(d), height(d), kc_b(d),                &!<-- crop
                              & soil_id, lyr(:)%et_frac, lyr(:)%h_, lyr(:)%k_expl, fw,        &!<-- soil
                              & opts%sim_mode, irr_method, date, cell_id, dtbls_args, h_pond, &!<-- misc.
                              & h_irr, kc_max, p_raw, fe                                      )!<-- outputs

    ! Solves the balance for the current cell on the current day (d)
    call solve_cell_balance(h_rain(d), et0(d),                                     &!<-- weather
                           & crop_id(d), kc_b(d), lai(d), cn_pheno(d),             &!<-- crop
                           & soil_id, h_pond, fw, fe, lyr,                         &!<-- soil
                           & h_e_24, h_inf_24, h_runoff,                           &!<-- fluxes
                           & h_irr, slope, irr_method, date, cell_id, kc_max, p_raw)!<-- misc.

    h_perc_24 = lyr(:)%h_perc_24
    h_t_24    = lyr(:)%h_t_24
    h_capil_24= lyr(:)%h_capil_24
    h_lyr     = lyr(:)%h_
end subroutine run_one_cell_one_day

! Rebuilds the soil_layer_status type array 'lyr' from the individual arrays passed as arguments
function rebuild_lyr_type(h_lyr, h_capil_24, h_perc_24, h_t_24) result(lyr)
    real(rk), intent(in) :: h_lyr(:), h_capil_24(:,24), h_perc_24(:,24), h_t_24(:,24)
    type(soil_layer_status) :: lyr(:)

    integer :: n_layers, i

    if (size(h_lyr) /= size(h_capil_24,1) .or. size(h_lyr) /= size(h_perc_24,1) .or. size(h_lyr) /= size(h_t_24,1)) then
        call loge("Error in rebuild_lyr_type: input arrays have inconsistent sizes.")
    end if

    n_layers = size(h_lyr)
    allocate(lyr(n_layers))

    do i = 1, n_layers
        lyr(i)%h_ = h_lyr(i)
        lyr(i)%h_capil_24 = h_capil_24(i,:)
        lyr(i)%h_perc_24  = h_perc_24(i,:)
        lyr(i)%h_t_24     = h_t_24(i,:)
    end do

    lyr%et_frac = no_value
    lyr%k_expl = no_value
end function rebuild_lyr_type
