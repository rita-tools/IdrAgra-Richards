module mod_loop
use mod_cell, only: cell_information
use mod_soil, only: soil_status
use mod_settings, only: opts, pars
use mod_crop, only: crop_time_series, update_crop_status
use mod_weather, only: weather_time_series, calc_forecast_rain
use mod_spacetime, only: get_daylight_hrs
use mod_solve_balance, only: solve_cell_balance
use mod_utility, only: rk, no_value, pause_and_stop
use mod_decision_tables, only: fetch_dtbls_arguments, update_dtbls_argument, dtbl_col_n, dtbl_crop_id, dtbl_t_rootzone
use mod_irrigation, only: calc_daily_irrigation, constrain_irrigation_request
use mod_et, only: distribute_et
use mod_output, only: write_balance, write_control_cell_pheno, write_control_cell_moisture
implicit none
private
public :: run_one_cell, pass_outputs

contains

subroutine run_one_cell(c, d, doy, date, weather_ts, crop_ts, soil_stat, cells, h_irr, is_in_turn, iu_supply_m3)
    integer, intent(in) :: c, d, doy
    character(len=10), intent(in) :: date
    type(weather_time_series), intent(in) :: weather_ts
    type(crop_time_series), intent(inout) :: crop_ts
    type(soil_status), intent(inout) :: soil_stat(:)
    type(cell_information), intent(in) :: cells(:)
    real(rk), intent(inout) :: h_irr(:)
    logical, intent(in), optional :: is_in_turn       ! todo: make mandatory when both standalone and coupled versions are updated
    real(rk), intent(inout), optional :: iu_supply_m3 ! todo: make mandatory when both standalone and coupled versions are updated

    real(rk) :: dtbl_args(dtbl_col_n)
    real(rk) :: h_forecast, kc_max, p_raw, temp_avg, dlh

    temp_avg = 0.5_rk * (weather_ts%temp_max(c,d) + weather_ts%temp_min(c,d))
    dlh = get_daylight_hrs(doy, cells(c)%latitude)

    ! Calculates forecast rain
    call calc_forecast_rain(weather_ts%h_rain(c,:), pars%fc_days, d, size(weather_ts%h_rain, dim=2), h_forecast)

    ! Stores decision table arguments in dtbl_args
    call fetch_dtbls_arguments(doy, crop_ts%gdd(c,d-1), soil_stat(c)%h_pond, soil_stat(c)%lyr(1)%h, h_forecast, &
                             & no_value, temp_avg, cells(c)%irr_method, crop_ts%id(c,d-1), dtbl_args            )

    ! Updates crop phenology and variables in crop_ts
    call update_crop_status(weather_ts%temp_max(c,d), weather_ts%temp_min(c,d), dlh, dtbl_args, date, c, &
                          & d, cells(c)%soil_id, cells(c)%landuse_id, doy, crop_ts, cells(c)%wtable_z    )
    call update_dtbls_argument(dtbl_args, dtbl_crop_id, crop_ts%id(c,d)) ! Now we know the updated crop IDs

    ! Uses the updated root length to get the exploration fraction and transpiration demand for each soil layer
    call distribute_et(crop_ts%root_z(c,d), crop_ts%id(c,d), cells(c)%soil_id, &
                     & date, c, soil_stat(c)%lyr, soil_stat(c)%t_rootzone      )
    call update_dtbls_argument(dtbl_args, dtbl_t_rootzone, soil_stat(c)%t_rootzone) ! Now we know t_rootzone

    ! Calculates daily irrigation demand. While at it, obtains some variables that are needed in solve_cell_balance() (p_raw, kc_max, fe)
    call calc_daily_irrigation(weather_ts%wind(c,d), weather_ts%hum_min(c,d), weather_ts%et0(c,d),          &!<-- weather
                             & crop_ts%id(c,d), crop_ts%height(c,d), crop_ts%kc_b(c,d),                     &!<-- crop
                             & cells(c)%soil_id, soil_stat(c)%lyr(:)%et_frac, soil_stat(c)%lyr(:)%h,        &!<-- soil
                             & soil_stat(c)%lyr(:)%k_expl, soil_stat(c)%fw,                                 &!<-- soil
                             & opts%sim_mode, cells(c)%irr_method, date, c, dtbl_args, soil_stat(c)%h_pond, &!<-- misc.
                             & h_irr(c), kc_max, p_raw, soil_stat(c)%fe                                     )!<-- outputs

    ! Potentially reduces irrigation demand based on turn and water availability in the irrigation unit (todo: these checks should probably live in calc_daily_irrigation)
    call constrain_irrigation_request(h_irr(c), cells(c)%area_m2, is_in_turn, iu_supply_m3)

    ! Solves the water balance, updating soil status and fluxes
    call solve_cell_balance(weather_ts%h_rain(c,d), weather_ts%et0(c,d), dlh,                                            &!<-- weather
                          & crop_ts%id(c,d), crop_ts%kc_b(c,d), crop_ts%lai(c,d), crop_ts%cn_pheno(c,d),                 &!<-- crop
                          & soil_stat(c)%h_pond, soil_stat(c)%fw, soil_stat(c)%fe, soil_stat(c)%h_de, soil_stat(c)%lyr,  &!<-- soil
                          & soil_stat(c)%h_e_24, soil_stat(c)%h_inf_24, soil_stat(c)%h_runoff, soil_stat(c)%h_intercept, &!<-- fluxes
                          & cells(c)%soil_id, cells(c)%slope, cells(c)%irr_method, cells(c)%wtable_z,                    &!<-- cell info
                          & h_irr(c), date, c, kc_max, p_raw, dtbl_args                                                  )!<-- misc.
end subroutine run_one_cell

! Acts as a link between the simulation loop and the output module.
subroutine pass_outputs(d, date, weather_ts, crop_ts, soil_stat, cells, h_irr)
    integer, intent(in) :: d
    character(len=10), intent(in) :: date
    type(weather_time_series), intent(in) :: weather_ts
    type(crop_time_series), intent(in) :: crop_ts
    type(soil_status), intent(in) :: soil_stat(:)
    type(cell_information), intent(in) :: cells(:)
    real(rk), intent(in) :: h_irr(:)

    ! todo: implement time-steps. Possibly a system with "save" variables to store cumulative daily values to print monthly or yearly
    if (trim(opts%time_step) /= "daily") then
        print *, "Currently, v3 only supports daily time steps for output. Please change the time step in idragra_parameters.txt"
        call pause_and_stop
    end if

    call write_balance(d, date, soil_stat, weather_ts, h_irr, cells(:)%soil_id)
    call write_control_cell_pheno(d, date, crop_ts, weather_ts%et0(:, d))
    call write_control_cell_moisture(d, date, soil_stat)
end subroutine pass_outputs

end module mod_loop
