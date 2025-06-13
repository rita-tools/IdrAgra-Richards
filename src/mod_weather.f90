module mod_weather
use mod_utility, only: rk, pi
use mod_spacetime, only: date, update_doy
implicit none
private
public :: weather_time_series, read_weather_ts, calc_et0

type weather_time_series  ! each variable is a 2d array (day of simulation, cell)
    real(rk), allocatable :: hum_max (:,:)
    real(rk), allocatable :: hum_min (:,:)
    real(rk), allocatable :: temp_max (:,:)
    real(rk), allocatable :: temp_min (:,:)
    real(rk), allocatable :: rad (:,:)
    real(rk), allocatable :: wind (:,:)
    real(rk), allocatable :: h_rain (:,:)
    real(rk), allocatable :: et0 (:,:)
    ! todo: add c02 conc
end type

contains

subroutine read_weather_ts(sim_length, tot_cells, weather_ts)
    integer, intent(in) :: sim_length, tot_cells
    type(weather_time_series), intent(out) :: weather_ts

    character(len=128) :: weather_folder = 'Input/Weather/'

    character(len=32) :: temp_max_file = 'temp_max.txt'
    character(len=32) :: temp_min_file = 'temp_min.txt'
    character(len=32) :: hum_max_file = 'hum_max.txt'
    character(len=32) :: hum_min_file = 'hum_min.txt'
    character(len=32) :: rad_file = 'rad.txt'
    character(len=32) :: wind_file = 'wind.txt'
    character(len=32) :: rain_file = 'rain.txt'

    weather_ts%temp_max = import_time_series(sim_length, tot_cells, weather_folder, temp_max_file)
    weather_ts%temp_min = import_time_series(sim_length, tot_cells, weather_folder, temp_min_file)
    weather_ts%hum_max = import_time_series(sim_length, tot_cells, weather_folder, hum_max_file)
    weather_ts%hum_min = import_time_series(sim_length, tot_cells, weather_folder, hum_min_file)
    weather_ts%rad = import_time_series(sim_length, tot_cells, weather_folder, rad_file)
    weather_ts%wind = import_time_series(sim_length, tot_cells, weather_folder, wind_file)
    weather_ts%h_rain = import_time_series(sim_length, tot_cells, weather_folder, rain_file)
end subroutine read_weather_ts

! todo: this is generic in structure; consider moving to mod_utility. Could be used to import some crop_ts if flagged as to be read from file.
! reads a txt file (with header) contaning an input time series (e.g. temp_max.txt, LAI.txt).
! Assumes that output_variable is a fixed array with sim_length and tot_cells as dimensions
! (this means it only works correctly for daily variables! For hourly, implement options%sim_length*24)
function import_time_series(sim_length, tot_cells, path, file_name) result(ts)
    integer, intent(in) :: sim_length, tot_cells
    character(len=*), intent(in) :: path, file_name
    real(rk), allocatable :: ts (:,:)
    integer :: unit, iostat, i
    character(256) :: full_path
    full_path = trim(path)//trim(file_name)

    open (newunit=unit, file=full_path, status="old", action="read", iostat=iostat)
    if (iostat /= 0) then
        print *, "Couldn't open file: ", file_name," in folder ", path,". Terminating..."
        stop
    end if
    read(unit, *) !skips a line (header)

    allocate(ts(sim_length, tot_cells)) !todo? consider allocating more space to allow weather forecasting after end date

    do i = 1, sim_length
        read(unit, *, iostat=iostat) ts(i, :) ! copy the entire row of the file into row "i" of the array
        if (iostat /= 0) then
            print *, "unexpectedly reached the end of file: ", file_name, ". Check that it covers the entire simulation period."
            print *, "Terminating..."
            stop
        end if
    end do
    close (unit)
end function import_time_series

! todo: implement c02 concentration's effect on canopy_res
subroutine calc_et0(tot_cells, sim_length, start_date, latitude, altitude, canopy_res, weather)
    type (date), intent(in) :: start_date
    integer, intent(in) :: tot_cells, sim_length
    real(rk), intent(in) :: latitude(:), altitude(:), canopy_res
    type (weather_time_series), intent(inout) :: weather

    real(rk) :: temp_max, temp_min, hum_max, hum_min, wind, rad, lat, alt
    integer :: c, d, doy, year

    allocate(weather%et0(sim_length, tot_cells))

    cell_by_cell: do c = 1, tot_cells
        doy = start_date%doy
        year = start_date%year
        lat = latitude(c)
        alt = altitude(c)

        day_by_day: do d = 1, sim_length
            temp_max = weather%temp_max(d, c)
            temp_min = weather%temp_min(d, c)
            hum_max = weather%hum_max(d, c)
            hum_min = weather%hum_min(d, c)
            wind = weather%wind(d, c)
            rad = weather%rad(d, c)

            weather%et0(d, c) = ET_reference(temp_max, temp_min, hum_max, hum_min, wind, rad, lat, alt, canopy_res, doy)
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
    real(rk)::SVP_max, SVP_min, SVP_ave ! saturation vapour pressure at T_max, T_min and average
    real(rk)::VP_act ! actual vapour pressure

    real(rk),parameter::cost_sol = 0.0820 ! solar contant [MJ m-2 min-1]
    real(rk),parameter::a_s = 0.25, b_s = 0.50    ! Other constants
    real(rk),parameter::albedo = 0.23  ! albedo [-] = 0.23 for grass reference crop!
    real(rk),parameter::sigma = 4.903E-9  ! Stefan-Boltzmann constant [MJ K-4 m-2 day-1]!

    ! (a) Calculate atmospheric parameters
    T_ave=(T_max+T_min)/2.!
    press_atm=101.3*((293-0.0065*alt_ws)/293)**5.26 ! atmospheric pressure at alt_ws m a.s.l. [kPa] !
    gamma=0.665E-3*press_atm ! psycometric const [kPa °C-1]!
    SVP_max=0.6108*EXP(17.27*T_max/(T_max+237.3)) ! saturation vapour pressure at T_max [kPa]!
    SVP_min=0.6108*EXP(17.27*T_min/(T_min+237.3)) ! saturation vapour pressure at T_min [kPa]!
    SVP_ave=(SVP_max+SVP_min)/2. ! daily average saturation vapour pressure [kPa]!
    delta_T = 4098*(0.6108*EXP(17.27*T_ave/(T_ave+237.3))) ! numerator of slope of saturation vapour pressure curve
    delta = delta_T/(T_ave+237.3)**2 ! slope of saturation vapour pressure curve [kPa °C-1]!
    VP_act=(SVP_min*(HUM_max/100)+SVP_max*(HUM_min/100))/2. ! actual vapour pression [kPa]!

    ! (b) Calculate net solar radiation
    alat=pi/180*lat_ws ! latitude in radians
    DR=1.+0.033*COS(2*pi*doy/365) ! inverse distance between Earth and Sun ! todo, %PS%: use 366 for leap years (after v2 testing)
    DL=0.409*SIN((2*pi*doy/365)-1.39) ! solar declination                  ! todo, %PS%: use 366 for leap years (after v2 testing)
    omegaS=ACOS(-TAN(alat)*TAN(DL)) ! sunset hour angle
    RA_T=24.0*60.0/pi*cost_sol*DR !
    RA=RA_T*(omegaS*SIN(alat)*SIN(DL)+COS(alat)*COS(DL)*SIN(omegaS)) ! extraterrestrial radiation [MJ m-2 day-1]!
    RSO=((a_s+b_s)+2E-5*alt_ws)*RA ! clear-sky solar radiation at lat_ws [MJ m-2 h-1]
    RNS=(1-albedo)*Rad_sol ! net solar (shortwave) radiation [MJ m-2 day-1]!
    RNL_T1=sigma*((T_max+273.16)**4+(T_min+273.16)**4)/2.!
    RNL_T2=RNL_T1*(0.34-0.14*SQRT(VP_act))!
    RNL=RNL_T2*(1.35*Rad_sol/RSO-0.35) ! net longwave radiation [MJ m-2 day-1]!
    RN=RNS-RNL ! net radiation [MJ m-2 day-1]

    ! (c) Calculate reference evapotranspiration
    W1=0.408*delta*RN ! G is small at daily scale 
    W2=gamma*900/(T_ave+273.)*Wind_vel*(SVP_ave-VP_act)
    W3=(delta+gamma*(1.+canopy_res*Wind_vel/208))
    et0=(W1+W2)/W3

    ! corrects negative ET0_T values
    if (et0 < 0.0) et0 = 0.0

end function ET_reference

end module mod_weather