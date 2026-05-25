module mod_loop
use mod_cell, only: cell_information
use mod_soil, only: soil_status
use mod_settings, only: opts, pars
use mod_crop, only: crop_time_series, update_crop_status
use mod_weather, only: weather_time_series, calc_forecast_rain
use mod_spacetime, only: get_daylight_hrs
use mod_solve_balance, only: solve_cell_balance
use mod_utility, only: rk, no_value
use mod_decision_tables, only: fetch_dtbls_arguments, update_dtbls_argument, dtbl_col_n, dtbl_crop_id, &
                             & dtbl_t_soil_weighted
use mod_irrigation, only: calc_daily_irrigation
use mod_et, only: distribute_et
implicit none
private
public :: run_one_cell

contains

subroutine run_one_cell(c, d, doy, date, weather_ts, crop_ts, soil_stat, cells, h_irr)
    integer, intent(in) :: c, d, doy
    character(len=10), intent(in) :: date
    type(weather_time_series), intent(in) :: weather_ts
    type(crop_time_series), intent(inout) :: crop_ts
    type(soil_status), intent(inout) :: soil_stat(:)
    type(cell_information), intent(in) :: cells(:)
    real(rk), intent(inout) :: h_irr(:)

    real(rk) :: dtbl_args(dtbl_col_n)
    real(rk) :: h_forecast, kc_max, p_raw, temp_avg, dlh

    temp_avg = 0.5_rk * (weather_ts%temp_max(c,d) + weather_ts%temp_min(c,d))
    dlh = get_daylight_hrs(doy, cells(c)%latitude)

    call calc_forecast_rain(weather_ts%h_rain(c,:), pars%fc_days, d, size(weather_ts%h_rain, dim=2), h_forecast)

    call fetch_dtbls_arguments(doy, crop_ts%gdd(c,d-1), soil_stat(c)%h_pond, soil_stat(c)%lyr(1)%h, h_forecast, &
                              & no_value, temp_avg, cells(c)%irr_method, crop_ts%id(c,d-1), dtbl_args)

    call update_crop_status(weather_ts%temp_max(c,d), weather_ts%temp_min(c,d), dlh, dtbl_args, date, c, &
                           & d, cells(c)%soil_id, cells(c)%landuse_id, doy, crop_ts, cells(c)%wtable_z)
    call update_dtbls_argument(dtbl_args, dtbl_crop_id, crop_ts%id(c,d))

    call distribute_et(crop_ts%root_z(c,d), crop_ts%id(c,d), cells(c)%soil_id, date, c, soil_stat(c)%lyr, &
                      & soil_stat(c)%t_rootzone)
    call update_dtbls_argument(dtbl_args, dtbl_t_soil_weighted, soil_stat(c)%t_rootzone)

    call calc_daily_irrigation(weather_ts%wind(c,d), weather_ts%hum_min(c,d), weather_ts%et0(c,d),           &
                              & crop_ts%id(c,d), crop_ts%height(c,d), crop_ts%kc_b(c,d),                    &
                              & cells(c)%soil_id, soil_stat(c)%lyr(:)%et_frac, soil_stat(c)%lyr(:)%h,       &
                              & soil_stat(c)%lyr(:)%k_expl, soil_stat(c)%fw,                                &
                              & opts%sim_mode, cells(c)%irr_method, date, c, dtbl_args, soil_stat(c)%h_pond,&
                              & h_irr(c), kc_max, p_raw, soil_stat(c)%fe                                    )

    call solve_cell_balance(weather_ts%h_rain(c,d), weather_ts%et0(c,d), dlh,                                  &
                           & crop_ts%id(c,d), crop_ts%kc_b(c,d), crop_ts%lai(c,d), crop_ts%cn_pheno(c,d),     &
                           & cells(c)%soil_id, soil_stat(c)%h_pond, soil_stat(c)%fw, soil_stat(c)%fe,         &
                           & soil_stat(c)%h_de, soil_stat(c)%lyr, soil_stat(c)%h_e_24, soil_stat(c)%h_inf_24, &
                           & soil_stat(c)%h_runoff, soil_stat(c)%h_intercept, cells(c)%slope,                 &
                           & cells(c)%irr_method, cells(c)%wtable_z, h_irr(c), date, c, kc_max, p_raw,        &
                           & dtbl_args)
end subroutine run_one_cell

end module mod_loop
