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
use mod_irrigation, only: calc_daily_irrigation
use mod_et, only: distribute_et
use mod_output, only: write_control_cells_outputs, write_spatial_outputs, write_network_link_flows
use mod_water_network, only: node_info, link_info, irrigation_unit_info, parallelization_rules, get_iu_supply, get_turn_status
implicit none
private
public :: run_one_cell, run_day_sequential, run_day_parallel, run_day_parallel_subset, pass_outputs

contains

subroutine run_day_sequential(d, doy, date, weather_ts, crop_ts, soil_stat, cells, h_irr, water_nodes, &
                            & network_links, irrigation_units, parallelization, iu_supply_m3           )
    integer, intent(in) :: d, doy
    character(len=10), intent(in) :: date
    type(weather_time_series), intent(in) :: weather_ts
    type(crop_time_series), intent(inout) :: crop_ts
    type(soil_status), intent(inout) :: soil_stat(:)
    type(cell_information), intent(in) :: cells(:)
    real(rk), intent(inout) :: h_irr(:)
    type(node_info), allocatable, intent(in) :: water_nodes(:)
    type(link_info), allocatable, intent(in) :: network_links(:)
    type(irrigation_unit_info), intent(in) :: irrigation_units(:)
    type(parallelization_rules), intent(in) :: parallelization
    real(rk), intent(inout) :: iu_supply_m3(:)

    integer :: level, pos, iu_idx, iu_levels_n, cell_idx, c
    logical :: is_in_turn

    iu_levels_n = size(parallelization%iu_level_start)

    ! IU levels are simulated sequentially (IUs in level x+1's can receive irrigation supply from IUs in level x)
    level_by_level: do level = 1, iu_levels_n

        ! Irrigation units in the same level are simulated in parallel
        !$omp parallel do default(shared) private(pos, iu_idx, is_in_turn) schedule(dynamic, 1)
        iu_by_iu: do pos = parallelization%iu_level_start(level), parallelization%iu_level_end(level)

            iu_idx = parallelization%iu_ordered_list(pos)
            is_in_turn = get_turn_status(irrigation_units(iu_idx), d)
            if (opts%use_water_availability .and. (is_in_turn .or. .not. opts%iu_flow_only_in_turn)) then
                iu_supply_m3(iu_idx) = get_iu_supply(water_nodes, network_links, irrigation_units, iu_idx, d, iu_supply_m3)
            end if

            cell_by_cell: do cell_idx = 1, size(irrigation_units(iu_idx)%cell_ids)

                c = irrigation_units(iu_idx)%cell_ids(cell_idx)
                call run_one_cell(c, d, doy, date, weather_ts, crop_ts, soil_stat, &
                                & cells, h_irr, iu_supply_m3(iu_idx), is_in_turn   )

            end do cell_by_cell

        end do iu_by_iu
        !$omp end parallel do

    end do level_by_level

end subroutine run_day_sequential

! Faster, fully parallelized loop. Does not allow a IU 
subroutine run_day_parallel(d, doy, date, weather_ts, crop_ts, soil_stat, cells, h_irr)
    integer, intent(in) :: d, doy
    character(len=10), intent(in) :: date
    type(weather_time_series), intent(in) :: weather_ts
    type(crop_time_series), intent(inout) :: crop_ts
    type(soil_status), intent(inout) :: soil_stat(:)
    type(cell_information), intent(in) :: cells(:)
    real(rk), intent(inout) :: h_irr(:)

    integer :: c

    !$omp parallel do default(shared) private(c) schedule(static)
    cell_by_cell: do c = 1, size(cells)
        call run_one_cell(c, d, doy, date, weather_ts, crop_ts, soil_stat, cells, h_irr)
    end do cell_by_cell
    !$omp end parallel do
end subroutine run_day_parallel

subroutine run_day_parallel_subset(d, doy, date, weather_ts, crop_ts, soil_stat, cells, h_irr, cell_ids)
    integer, intent(in) :: d, doy, cell_ids(:)
    character(len=10), intent(in) :: date
    type(weather_time_series), intent(in) :: weather_ts
    type(crop_time_series), intent(inout) :: crop_ts
    type(soil_status), intent(inout) :: soil_stat(:)
    type(cell_information), intent(in) :: cells(:)
    real(rk), intent(inout) :: h_irr(:)

    integer :: i, c

    !$omp parallel do default(shared) private(i, c) schedule(static)
    do i = 1, size(cell_ids)
        c = cell_ids(i)
        call run_one_cell(c, d, doy, date, weather_ts, crop_ts, soil_stat, cells, h_irr)
    end do
    !$omp end parallel do
end subroutine run_day_parallel_subset

subroutine run_one_cell(c, d, doy, date, weather_ts, crop_ts, soil_stat, cells, h_irr, iu_supply_m3, is_in_turn)
    integer, intent(in) :: c, d, doy
    character(len=10), intent(in) :: date
    type(weather_time_series), intent(in) :: weather_ts
    type(crop_time_series), intent(inout) :: crop_ts
    type(soil_status), intent(inout) :: soil_stat(:)
    type(cell_information), intent(in) :: cells(:)
    real(rk), intent(inout) :: h_irr(:)
    real(rk), intent(inout), optional :: iu_supply_m3
    logical, intent(in), optional :: is_in_turn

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
    call calc_daily_irrigation(weather_ts%wind(c,d), weather_ts%hum_min(c,d), temp_avg, weather_ts%et0(c,d),    &!<-- weather
                             & crop_ts%id(c,d), crop_ts%height(c,d), crop_ts%kc_b(c,d),                         &!<-- crop
                             & cells(c)%soil_id, soil_stat(c)%lyr(:)%et_frac, soil_stat(c)%lyr(:)%h,            &!<-- soil
                             & soil_stat(c)%lyr(:)%k_expl, soil_stat(c)%fw,                                     &!<-- soil
                             & cells(c)%irr_method, date, c, dtbl_args, soil_stat(c)%h_pond, cells(c)%appl_eff, &!<-- misc.
                             & cells(c)%area_m2, iu_supply_m3, is_in_turn,                                      &!<-- distribution
                             & h_irr(c), kc_max, p_raw, soil_stat(c)%fe                                         )!<-- outputs

    ! Solves the water balance, updating soil status and fluxes
    call solve_cell_balance(weather_ts%h_rain(c,d), weather_ts%et0(c,d), dlh,                                            &!<-- weather
                          & crop_ts%id(c,d), crop_ts%kc_b(c,d), crop_ts%lai(c,d), crop_ts%cn_pheno(c,d),                 &!<-- crop
                          & soil_stat(c)%h_pond, soil_stat(c)%fw, soil_stat(c)%fe, soil_stat(c)%h_de, soil_stat(c)%lyr,  &!<-- soil
                          & soil_stat(c)%h_e_24, soil_stat(c)%h_inf_24, soil_stat(c)%h_preferential_flow_bottom_24,      &!<-- fluxes
                          & soil_stat(c)%h_runoff, soil_stat(c)%h_intercept,                                             &!<-- fluxes
                          & cells(c)%soil_id, cells(c)%slope, cells(c)%irr_method, cells(c)%wtable_z,                    &!<-- cell info
                          & h_irr(c), date, c, kc_max, p_raw, dtbl_args                                                  )!<-- misc.
end subroutine run_one_cell

! Acts as a link between the simulation loop and the output module.
subroutine pass_outputs(d, date, weather_ts, crop_ts, soil_stat, cells, h_irr, network_links, q_link_flow)
    integer, intent(in) :: d
    character(len=10), intent(in) :: date
    type(weather_time_series), intent(in) :: weather_ts
    type(crop_time_series), intent(in) :: crop_ts
    type(soil_status), intent(in) :: soil_stat(:)
    type(cell_information), intent(in) :: cells(:)
    real(rk), intent(in) :: h_irr(:)
    type(link_info), intent(in), optional :: network_links(:)
    real(rk), intent(in), optional :: q_link_flow(:)

    call write_control_cells_outputs(d, date, soil_stat, weather_ts, h_irr, cells(:)%soil_id, crop_ts)

    call write_spatial_outputs(d, date, soil_stat, weather_ts, h_irr, crop_ts)

    if (opts%use_water_availability .and. present(network_links) .and. present(q_link_flow)) then
        call write_network_link_flows(d, date, network_links, q_link_flow)
    end if
end subroutine pass_outputs

end module mod_loop
