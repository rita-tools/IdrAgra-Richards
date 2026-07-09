module mod_weather
use, intrinsic :: ieee_exceptions
use netcdf
use mod_utility, only: rk, pi, no_value, itop, itoa, pause_and_stop
use mod_spacetime, only: update_doy, parse_date, date_to_ordinal
use mod_settings, only: paths, opts, pars
use mod_technical, only: delimiter
use mod_logger, only: loge, logw, logi
use mod_technical, only: suspend_ieee_halting, restore_ieee_halting
implicit none
private
public :: weather_time_series, read_weather_ts, calc_et0, calc_forecast_rain

type weather_time_series ! each variable is a 2d array (cell, day of simulation)
    real(rk), allocatable :: hum_max (:,:)
    real(rk), allocatable :: hum_min (:,:)
    real(rk), allocatable :: temp_max (:,:)
    real(rk), allocatable :: temp_min (:,:)
    real(rk), allocatable :: rad (:,:)
    real(rk), allocatable :: wind (:,:)
    real(rk), allocatable :: h_rain (:,:)
    real(rk), allocatable :: et0 (:,:)
end type

contains

subroutine read_weather_ts(weather_ts)
    type(weather_time_series), intent(out) :: weather_ts
    integer :: ncid, start_idx, weather_cells
    logical :: halt_invalid, halt_divzero, halt_overflow

    call suspend_ieee_halting(halt_invalid, halt_divzero, halt_overflow)
    call open_weather_nc(ncid)
    call validate_weather_dimensions(ncid, start_idx, weather_cells)

    call read_weather_var(ncid, 'temp_max', start_idx, weather_cells, weather_ts%temp_max)
    call read_weather_var(ncid, 'temp_min', start_idx, weather_cells, weather_ts%temp_min)
    call read_weather_var(ncid, 'hum_max',  start_idx, weather_cells, weather_ts%hum_max)
    call read_weather_var(ncid, 'hum_min',  start_idx, weather_cells, weather_ts%hum_min)
    call read_weather_var(ncid, 'rad',      start_idx, weather_cells, weather_ts%rad)
    call read_weather_var(ncid, 'wind',     start_idx, weather_cells, weather_ts%wind)
    call read_weather_var(ncid, 'rain',     start_idx, weather_cells, weather_ts%h_rain)

    call nc_check(nf90_close(ncid), 'closing weather NetCDF file')
    call restore_ieee_halting(halt_invalid, halt_divzero, halt_overflow)
end subroutine read_weather_ts

subroutine calc_et0(latitude, altitude, weather)
    real(rk), intent(in) :: latitude(:), altitude(:)
    type (weather_time_series), intent(inout) :: weather

    real(rk), allocatable :: canopy_res(:)
    real(rk) :: temp_max, temp_min, hum_max, hum_min, wind, rad, lat, alt
    integer :: c, d, doy, year

    call calc_canopy_res(canopy_res)
    allocate(weather%et0(opts%tot_cells, opts%sim_length))

    cell_by_cell: do c = 1, opts%tot_cells
        doy = opts%start_date%doy
        year = opts%start_date%year
        lat = latitude(c)
        alt = altitude(c)

        day_by_day: do d = 1, opts%sim_length
            temp_max = weather%temp_max(c, d)
            temp_min = weather%temp_min(c, d)
            hum_max = weather%hum_max(c, d)
            hum_min = weather%hum_min(c, d)
            wind = weather%wind(c, d)
            rad = weather%rad(c, d)

            weather%et0(c, d) = ET_reference(temp_max, temp_min, hum_max, hum_min, wind, rad, lat, alt, canopy_res(year), doy)
            call update_doy(doy, year)
        end do day_by_day
    end do cell_by_cell
end subroutine

! from idragra_v2 (small changes)
! calculates reference evapotranspiration according to FAO56; also considers elevation
pure function ET_reference(T_max, T_min, HUM_max, HUM_min, Wind_vel, Rad_sol, lat_ws, alt_ws, canopy_res, doy) result(h_et0)
    integer, intent(in) :: doy
    real(rk), intent(in) :: T_max, T_min, HUM_max, HUM_min, Wind_vel, Rad_sol, lat_ws, alt_ws
    real(rk), intent(in) :: canopy_res

    real(rk) :: h_et0, T_ave, press_atm, gamma, delta_T, delta, alat, DR, DL, omegaS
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
    h_et0=(W1+W2)/W3

    ! Ensures h_et0 is positive
    if (h_et0 < 0._rk) h_et0 = 0._rk
end function ET_reference

subroutine calc_canopy_res(canopy_res)
    real(rk), intent(out), allocatable :: canopy_res(:)
    integer :: start_year, end_year

    start_year = opts%start_date%year
    end_year = opts%end_date%year
    allocate(canopy_res(start_year:end_year)) ! Allocates the array between e.g. 2019:2025
    canopy_res(:) = no_value

    if (opts%is_canopy_res_fixed) then
        canopy_res(:) = pars%canopy_res_fixd ! --> set fixed value read in input for all years; leaves subroutine

    else ! Looks up annual CO2 concentration in the weather NetCDF file.
        call read_canopy_res_from_nc(canopy_res)
    end if
end subroutine calc_canopy_res

subroutine open_weather_nc(ncid)
    integer, intent(out) :: ncid
    character(len=1024) :: path

    path = weather_nc_path()
    call logi('Reading weather NetCDF file: '//trim(path))
    call nc_check(nf90_open(trim(path), NF90_NOWRITE, ncid), 'opening '//trim(path))
end subroutine open_weather_nc

function weather_nc_path() result(path)
    character(len=1024) :: path
    character(len=1024) :: candidate
    logical :: exists

    candidate = append_path_local(paths%weath_fold, paths%weather_nc)
    inquire(file=trim(candidate), exist=exists)
    if (exists) then
        path = candidate
        return
    end if

    candidate = append_path_local(paths%wd, paths%weather_nc)
    inquire(file=trim(candidate), exist=exists)
    if (exists) then
        path = candidate
        return
    end if

    call loge('Cannot find weather NetCDF file "'//trim(paths%weather_nc)//'" in WeatherPath "'//&
            & trim(paths%weath_fold)//'" or in the simulation root "'//trim(paths%wd)//'".')
    call pause_and_stop
    path = ''
end function weather_nc_path

function append_path_local(base, child) result(path)
    character(len=*), intent(in) :: base, child
    character(len=1024) :: path
    integer :: n

    if (len_trim(base) == 0) then
        path = trim(child)
        return
    end if

    n = len_trim(base)
    if (base(n:n) == '/' .or. base(n:n) == '\') then
        path = trim(base)//trim(child)
    else
        path = trim(base)//trim(delimiter)//trim(child)
    end if
end function append_path_local

subroutine validate_weather_dimensions(ncid, start_idx, weather_cells)
    integer, intent(in) :: ncid
    integer, intent(out) :: start_idx, weather_cells

    integer :: cell_dimid, time_dimid, cell_n, time_n

    call nc_check(nf90_inq_dimid(ncid, 'cell', cell_dimid), 'finding weather dimension "cell"')
    call nc_check(nf90_inq_dimid(ncid, 'time', time_dimid), 'finding weather dimension "time"')
    call nc_check(nf90_inquire_dimension(ncid, cell_dimid, len=cell_n), 'reading weather cell dimension')
    call nc_check(nf90_inquire_dimension(ncid, time_dimid, len=time_n), 'reading weather time dimension')

    weather_cells = cell_n
    if (cell_n < opts%tot_cells) then
        call logw('Weather NetCDF file contains '//itoa(cell_n)//' weather cells, but cell_info defines '//&
                & itoa(opts%tot_cells)//' simulation cells. Missing cells will reuse the last weather cell.')
    else if (cell_n > opts%tot_cells) then
        call logw('Weather NetCDF file contains '//itoa(cell_n)//' weather cells, but cell_info defines only '//&
                & itoa(opts%tot_cells)//' simulation cells. Extra weather cells will be ignored.')
    end if

    start_idx = find_weather_start_index(ncid, time_n)
    if (start_idx + opts%sim_length - 1 > time_n) then
        call loge('Weather NetCDF file does not contain enough timesteps for the requested simulation. Start index is '//&
                & itoa(start_idx)//', requested length is '//itoa(opts%sim_length)//', file time dimension is '//itoa(time_n)//'.')
        call pause_and_stop
    end if
end subroutine validate_weather_dimensions

function find_weather_start_index(ncid, time_n) result(start_idx)
    integer, intent(in) :: ncid, time_n
    integer :: start_idx

    integer :: time_varid, status, i, expected_offset
    integer, allocatable :: time_values(:)
    character(len=128) :: units

    call nc_check(nf90_inq_varid(ncid, 'time', time_varid), 'finding weather variable "time"')

    units = ''
    status = nf90_get_att(ncid, time_varid, 'units', units)
    if (status /= NF90_NOERR) then
        call logw('Weather NetCDF time variable has no units attribute. Assuming the first timestep is the simulation start.')
        start_idx = 1
        return
    end if

    expected_offset = simulation_start_offset_from_time_units(trim(units))
    if (expected_offset == huge(expected_offset)) then
        call logw('Could not parse weather NetCDF time units "'//trim(units)//&
                &'". Assuming the first timestep is the simulation start.')
        start_idx = 1
        return
    end if

    allocate(time_values(time_n))
    call nc_check(nf90_get_var(ncid, time_varid, time_values), 'reading weather time values')

    start_idx = 0
    do i = 1, time_n
        if (time_values(i) == expected_offset) then
            start_idx = i
            exit
        end if
    end do

    if (start_idx == 0) then
        call loge('Weather NetCDF time axis does not contain simulation start date offset '//&
                & itoa(expected_offset)//' from units "'//trim(units)//'".')
        call pause_and_stop
    end if
end function find_weather_start_index

function simulation_start_offset_from_time_units(units) result(offset)
    character(len=*), intent(in) :: units
    integer :: offset

    integer :: pos, ios, yyyy, mm, dd
    character(len=10) :: base_date_string

    offset = huge(offset)
    pos = index(units, 'days since ')
    if (pos /= 1) return
    if (len_trim(units) < 21) return

    base_date_string = units(12:21)
    read(base_date_string, '(I4,1X,I2,1X,I2)', iostat=ios) yyyy, mm, dd
    if (ios /= 0) return

    offset = date_to_ordinal(opts%start_date) - date_to_ordinal(parse_date(base_date_string))
end function simulation_start_offset_from_time_units

subroutine read_weather_var(ncid, var_name, start_idx, weather_cells, values)
    integer, intent(in) :: ncid, start_idx, weather_cells
    character(len=*), intent(in) :: var_name
    real(rk), allocatable, intent(out) :: values(:,:)

    integer :: varid, cell_dimid, time_dimid, ndims, n_read
    integer :: dimids(NF90_MAX_VAR_DIMS)
    real(rk), allocatable :: nc_values(:,:), nc_values_time_cell(:,:)

    call nc_check(nf90_inq_varid(ncid, trim(var_name), varid), 'finding weather variable "'//trim(var_name)//'"')
    call nc_check(nf90_inquire_variable(ncid, varid, ndims=ndims, dimids=dimids), &
                & 'checking weather variable "'//trim(var_name)//'"')
    call nc_check(nf90_inq_dimid(ncid, 'cell', cell_dimid), 'finding weather dimension "cell"')
    call nc_check(nf90_inq_dimid(ncid, 'time', time_dimid), 'finding weather dimension "time"')

    if (ndims /= 2) then
        call loge('Weather variable "'//trim(var_name)//'" must have two dimensions: cell and time.')
        call pause_and_stop
    end if
    if (.not. ((dimids(1) == cell_dimid .and. dimids(2) == time_dimid) .or. &
             & (dimids(1) == time_dimid .and. dimids(2) == cell_dimid))) then
        call loge('Weather variable "'//trim(var_name)//'" must have cell and time dimensions.')
        call pause_and_stop
    end if

    n_read = min(weather_cells, opts%tot_cells)
    allocate(values(opts%tot_cells, opts%sim_length))

    if (dimids(1) == cell_dimid) then
        allocate(nc_values(n_read, opts%sim_length))
        call nc_check(nf90_get_var(ncid, varid, nc_values, start=[1, start_idx], count=[n_read, opts%sim_length]), &
                    & 'reading weather variable "'//trim(var_name)//'"')
    else
        allocate(nc_values_time_cell(opts%sim_length, n_read))
        allocate(nc_values(n_read, opts%sim_length))
        call nc_check(nf90_get_var(ncid, varid, nc_values_time_cell, start=[start_idx, 1], count=[opts%sim_length, n_read]), &
                    & 'reading weather variable "'//trim(var_name)//'"')
        nc_values = transpose(nc_values_time_cell)
    end if

    values(1:n_read, :) = nc_values
    if (n_read < opts%tot_cells) then
        values(n_read + 1:opts%tot_cells, :) = spread(nc_values(n_read, :), dim=1, &
                                                    & ncopies=opts%tot_cells - n_read)
    end if
end subroutine read_weather_var

subroutine read_canopy_res_from_nc(canopy_res)
    real(rk), intent(inout) :: canopy_res(:)

    integer :: ncid, year_dimid, year_varid, co2_varid, n_years, i, year, res_idx
    integer, allocatable :: years(:)
    real(rk), allocatable :: co2(:)
    logical :: halt_invalid, halt_divzero, halt_overflow

    call suspend_ieee_halting(halt_invalid, halt_divzero, halt_overflow)
    call open_weather_nc(ncid)
    call nc_check(nf90_inq_dimid(ncid, 'year', year_dimid), 'finding weather dimension "year"')
    call nc_check(nf90_inquire_dimension(ncid, year_dimid, len=n_years), 'reading weather year dimension')
    call nc_check(nf90_inq_varid(ncid, 'year', year_varid), 'finding weather variable "year"')
    call nc_check(nf90_inq_varid(ncid, 'co2_concentration', co2_varid), &
                & 'finding weather variable "co2_concentration"')

    allocate(years(n_years))
    allocate(co2(n_years))
    call nc_check(nf90_get_var(ncid, year_varid, years), 'reading weather years')
    call nc_check(nf90_get_var(ncid, co2_varid, co2), 'reading CO2 concentration')
    call nc_check(nf90_close(ncid), 'closing weather NetCDF file')
    call restore_ieee_halting(halt_invalid, halt_divzero, halt_overflow)

    do year = opts%start_date%year, opts%end_date%year
        res_idx = year - opts%start_date%year + 1
        do i = 1, n_years
            if (years(i) == year) then
                canopy_res(res_idx) = calc_res_from_co2(co2(i))
                exit
            end if
        end do
    end do

    do year = opts%start_date%year, opts%end_date%year
        res_idx = year - opts%start_date%year + 1
        if (canopy_res(res_idx) == no_value) then
            call loge('Weather NetCDF file does not define co2_concentration for simulation year '//itop(year)//'.')
            call pause_and_stop
        end if
    end do
end subroutine read_canopy_res_from_nc

subroutine nc_check(status, action)
    integer, intent(in) :: status
    character(len=*), intent(in) :: action

    if (status == NF90_NOERR) return
    call loge('NetCDF error while '//trim(action)//': '//trim(nf90_strerror(status)))
    call pause_and_stop
end subroutine nc_check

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
