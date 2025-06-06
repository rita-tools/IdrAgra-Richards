module mod_weather
use mod_utility, only: rk
implicit none
private
public :: weather_time_series, read_weather_ts

type weather_time_series  ! each variable is a 2d array (day of simulation, cell)
    real(rk), allocatable :: hum_max (:,:)
    real(rk), allocatable :: hum_min (:,:)
    real(rk), allocatable :: temp_max (:,:)
    real(rk), allocatable :: temp_min (:,:)
    real(rk), allocatable :: rad (:,:)
    real(rk), allocatable :: wind (:,:)
    real(rk), allocatable :: h_rain (:,:)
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

    print *, 'Weather time series succesfully imported!'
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

end module mod_weather
! todo: implement et0 calculation here