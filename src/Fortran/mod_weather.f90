module mod_weather
use mod_utility, only: rk, pi, pause_and_stop, open_input_file, no_value, itop, split_into_tokens
use mod_spacetime, only: date, update_doy
use mod_settings, only: paths, arg, opts, pars
use mod_logger, only: loge, logw, logi
implicit none
private
public :: weather_time_series, read_weather_ts, calc_et0, calc_forecast_rain

type weather_time_series  ! each variable is a 2d array (day of simulation, cell)
    real(rk), allocatable :: hum_max (:,:)
    real(rk), allocatable :: hum_min (:,:)
    real(rk), allocatable :: temp_max (:,:)
    real(rk), allocatable :: temp_min (:,:)
    real(rk), allocatable :: rad (:,:)
    real(rk), allocatable :: wind (:,:)
    real(rk), allocatable :: h_rain (:,:)
    real(rk), allocatable :: et0 (:,:)
    ! todo: add c02 conc?
end type

contains

subroutine read_weather_ts(weather_ts)
    type(weather_time_series), intent(out) :: weather_ts
    integer :: sim_length, tot_cells

    sim_length = opts%sim_length
    tot_cells = opts%tot_cells

    weather_ts%temp_max = import_time_series(sim_length, tot_cells, paths%weath_fold, paths%temp_max)
    weather_ts%temp_min = import_time_series(sim_length, tot_cells, paths%weath_fold, paths%temp_min)
    weather_ts%hum_max = import_time_series(sim_length, tot_cells, paths%weath_fold, paths%hum_max)
    weather_ts%hum_min = import_time_series(sim_length, tot_cells, paths%weath_fold, paths%hum_min)
    weather_ts%rad = import_time_series(sim_length, tot_cells, paths%weath_fold, paths%rad)
    weather_ts%wind = import_time_series(sim_length, tot_cells, paths%weath_fold, paths%wind)
    weather_ts%h_rain = import_time_series(sim_length, tot_cells, paths%weath_fold, paths%rain)
end subroutine read_weather_ts

! todo: this is generic in structure; consider moving to mod_utility. Could be used to import some crop_ts if flagged as to be read from file.
! reads a txt file (with header) contaning an input time series (e.g. temp_max.txt, LAI.txt).
! Assumes that output_variable is a fixed array with sim_length and tot_cells as dimensions
! (this means it only works correctly for daily variables! For hourly, implement options%sim_length*24)
function import_time_series(sim_length, tot_cells, path, file_name) result(ts)
    integer, intent(in) :: sim_length, tot_cells
    character(len=*), intent(in) :: path, file_name
    real(rk), allocatable :: ts (:,:)
    integer :: unit, ios, i
    character(256) :: full_path

    full_path = trim(path)//trim(file_name)
    call open_input_file(full_path, arg%reckless, unit)

    allocate(ts(sim_length, tot_cells)) !todo? consider allocating more space to allow weather forecasting after end date

    do i = 1, sim_length
        read(unit, *, iostat=ios) ts(i, :) ! copy the entire row of the file into row "i" of the array
        if (ios /= 0) then
            call loge('unexpectedly reached the end of file "'//trim(file_name)//'". &
                     &Check that it covers the entire simulation period.')
            call pause_and_stop
        end if
    end do
    close (unit)
end function import_time_series

subroutine calc_et0(latitude, altitude, weather)
    real(rk), intent(in) :: latitude(:), altitude(:)
    type (weather_time_series), intent(inout) :: weather

    real(rk), allocatable :: canopy_res(:)
    real(rk) :: temp_max, temp_min, hum_max, hum_min, wind, rad, lat, alt
    integer :: c, d, doy, year

    call calc_canopy_res(canopy_res)
    allocate(weather%et0(opts%sim_length, opts%tot_cells))

    cell_by_cell: do c = 1, opts%tot_cells
        doy = opts%start_date%doy
        year = opts%start_date%year
        lat = latitude(c)
        alt = altitude(c)

        day_by_day: do d = 1, opts%sim_length
            temp_max = weather%temp_max(d, c)
            temp_min = weather%temp_min(d, c)
            hum_max = weather%hum_max(d, c)
            hum_min = weather%hum_min(d, c)
            wind = weather%wind(d, c)
            rad = weather%rad(d, c)

            weather%et0(d, c) = ET_reference(temp_max, temp_min, hum_max, hum_min, wind, rad, lat, alt, canopy_res(year), doy)
            call update_doy(doy, year)
        end do day_by_day
    end do cell_by_cell
end subroutine

! from idragra_v2 (small changes)
! calculates reference evapotranspiration according to FAO56; also considers elevation
pure function ET_reference(T_max, T_min, HUM_max, HUM_min, Wind_vel, Rad_sol, lat_ws, alt_ws, canopy_res, doy) result(et0)
    integer, intent(in) :: doy
    real(rk), intent(in) :: T_max, T_min, HUM_max, HUM_min, Wind_vel, Rad_sol, lat_ws, alt_ws
    real(rk), intent(in) :: canopy_res

    real(rk) :: et0, T_ave, press_atm, gamma, delta_T, delta, alat, DR, DL, omegaS
    real(rk) :: RA_T, RA, RSO, RNS, RNL_T1, RNL_T2, RNL, RN, W1, W2, W3
    real(rk) :: SVP_max, SVP_min, SVP_ave ! saturation vapour pressure at T_max, T_min and average
    real(rk) :: VP_act ! actual vapour pressure

    real(rk), parameter :: cost_sol = 0.0820      ! solar contant [MJ m-2 min-1]
    real(rk), parameter :: a_s = 0.25, b_s = 0.50 ! Other constants
    real(rk), parameter :: albedo = 0.23          ! albedo [-] = 0.23 for grass reference crop
    real(rk), parameter :: sigma = 4.903E-9       ! Stefan-Boltzmann constant [MJ K-4 m-2 day-1]

    ! (a) Calculates atmospheric parameters
    T_ave=(T_max+T_min)/2._rk
    press_atm=101.3_rk*((293._rk-0.0065_rk*alt_ws)/293._rk)**5.26_rk ! atmospheric pressure at alt_ws m a.s.l. [kPa]
    gamma=0.665E-3_rk*press_atm ! psycometric const [kPa °C-1]
    SVP_max=0.6108_rk*EXP(17.27_rk*T_max/(T_max+237.3_rk)) ! saturation vapour pressure at T_max [kPa]
    SVP_min=0.6108_rk*EXP(17.27_rk*T_min/(T_min+237.3_rk)) ! saturation vapour pressure at T_min [kPa]
    SVP_ave=(SVP_max+SVP_min)/2._rk ! daily average saturation vapour pressure [kPa]
    delta_T = 4098._rk*(0.6108_rk*EXP(17.27_rk*T_ave/(T_ave+237.3_rk))) ! numerator of slope of saturation vapour pressure curve
    delta = delta_T/(T_ave+237.3_rk)**2._rk ! slope of saturation vapour pressure curve [kPa °C-1]
    VP_act=(SVP_min*(HUM_max/100._rk)+SVP_max*(HUM_min/100))/2._rk ! actual vapour pressure [kPa]

    ! (b) Calculates net solar radiation
    alat=pi/180._rk*lat_ws ! latitude in radians
    DR=1._rk+0.033_rk*COS(2._rk*pi*doy/365._rk) ! inverse distance between Earth and Sun ! todo, %PS%: use 366 for leap years (after v2 testing)
    DL=0.409_rk*SIN((2._rk*pi*doy/365._rk)-1.39_rk) ! solar declination                  ! todo, %PS%: use 366 for leap years (after v2 testing)
    omegaS=ACOS(-TAN(alat)*TAN(DL)) ! sunset hour angle
    RA_T=24.0_rk*60.0_rk/pi*cost_sol*DR
    RA=RA_T*(omegaS*SIN(alat)*SIN(DL)+COS(alat)*COS(DL)*SIN(omegaS)) ! extraterrestrial radiation [MJ m-2 day-1]
    RSO=((a_s+b_s)+2.0E-5_rk*alt_ws)*RA ! clear-sky solar radiation at lat_ws [MJ m-2 h-1]
    RNS=(1-albedo)*Rad_sol ! net solar (shortwave) radiation [MJ m-2 day-1]
    RNL_T1=sigma*((T_max+273.16_rk)**4+(T_min+273.16_rk)**4._rk)/2._rk
    RNL_T2=RNL_T1*(0.34_rk-0.14_rk*SQRT(VP_act))
    RNL=RNL_T2*(1.35_rk*Rad_sol/RSO-0.35_rk) ! net longwave radiation [MJ m-2 day-1]
    RN=RNS-RNL ! net radiation [MJ m-2 day-1]

    ! (c) Calculates reference evapotranspiration
    W1=0.408_rk*delta*RN ! G is small at daily scale
    W2=gamma*900._rk/(T_ave+273._rk)*Wind_vel*(SVP_ave-VP_act)
    W3=(delta+gamma*(1._rk+canopy_res*Wind_vel/208._rk))
    et0=(W1+W2)/W3

    ! corrects negative ET0 values
    if (et0 < 0) et0 = 0.0

end function ET_reference

subroutine calc_canopy_res(canopy_res)
    real(rk), intent(out), allocatable :: canopy_res(:)
    real(rk) :: co2_conc
    integer :: start_year, end_year, unit, ios, year, n_tokens, i
    character(len=512) :: path, line
    character(len=32), dimension(2) :: tokens

    start_year = opts%start_date%year
    end_year = opts%end_date%year
    allocate(canopy_res(start_year:end_year)) ! Allocates the array between e.g. 2019:2025
    canopy_res(:) = no_value

    if (opts%is_canopy_res_fixed) then
        canopy_res(:) = pars%canopy_res_fixd ! --> set fixed value read in input for all years; leaves subroutine

    else ! Looks up CO2 concentration on a file
        path = trim(paths%weath_fold)//trim(paths%co2_conc)
        call open_input_file(path, arg%reckless, unit)
        i = 0
        do
            i = i + 1
            read(unit, '(A)', iostat=ios) line
            call split_into_tokens(line, tokens, n_tokens)
            if (n_tokens /= 2 .or. ios /= 0) then
                call logw('Unexpected format of line'//itop(i)//'in file '//trim(path)//': '//trim(line))
            end if
            read(tokens(1), *) year
            read(tokens(2), *) co2_conc
            if (year >= start_year .and. year <= end_year) then
                canopy_res(year) = calc_res_from_co2(co2_conc)
            end if
            if (all(canopy_res(:) /= no_value)) exit
        end do
    end if
end subroutine calc_canopy_res

function calc_res_from_co2(co2_conc) result(can_res)
    real(rk), intent(in) :: co2_conc
    real(rk) :: leaf_cond, leaf_res, can_res

    leaf_cond = 1._rk / 100._rk * (1.4_rk - 0.4_rk * (co2_conc / 330._rk))
    leaf_res = 1._rk / leaf_cond
    can_res = leaf_res / (0.5_rk * 24._rk * 0.12_rk) ! FAO56 pag. 22
end function calc_res_from_co2

subroutine calc_forecast_rain(h_rain, max_fc_days, curr_day, last_day, h_forecast)
    real(rk), intent(in) :: h_rain(:)
    integer, intent(in) :: max_fc_days, curr_day, last_day
    real(rk), intent(out) :: h_forecast
    integer :: days_left, fc_days

    days_left = last_day - curr_day
    fc_days = min(max_fc_days, days_left) ! avoids unexpected behaviour in the final simulation days

    h_forecast = sum(h_rain(curr_day : curr_day+fc_days))
end subroutine calc_forecast_rain

end module mod_weather