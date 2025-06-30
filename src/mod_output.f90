module mod_output
use mod_initialization, only: soil_status, cell_info, io_units
use mod_settings, only: options, paths
use mod_weather, only: weather_time_series
use mod_databases, only: soil_db
use mod_utility, only: rk, itoa, ftoa
implicit none
private
public :: print_outputs, write_daily_outputs, print_iterations_log

contains
subroutine print_outputs(soil_stat)
    type(soil_status), intent(in) :: soil_stat(:)
    integer :: i, j
    print *, "Printing final condition for selected cell(s)..."
    do i = 1, options%tot_cells
        if (any(options%control_cells(:) == i)) then ! only prints condition if cell ID is found within options%control_cells()
            print *, ''
            print *, "Cell", itoa(i)
            print *, "Pond height:", ftoa(soil_stat(i)%h_pond)
            do j = 1, size(soil_stat(i)%lyr)
                print *, "Moisture in layer", trim(itoa(j)), ":", ftoa(soil_stat(i)%lyr(j)%h_)
            end do
        end if
    end do
end subroutine print_outputs

subroutine write_daily_outputs(dos, date, soil, cell, weather, h_irr_day)
    integer, intent(in) :: dos
    character(len=10), intent(in) :: date
    type (weather_time_series), intent(in) :: weather
    type (cell_info), intent(in) :: cell(:)
    type(soil_status), intent(in) :: soil(:)
    real(rk), intent(in) :: h_irr_day(:)
    real(rk) :: h, pond, perc, irr, inf, e, t, rain
    integer :: i, layer
    character(len=128) :: form1, form2

form1='(I10, 1X, A10, 1X, I10, 1X, I10, 1X, F10.2, 1X, F10.2, 1X, F10.2, 1X, F10.2, 1X, F10.2, 1X, F10.2, 1X, F10.2, 1X, F10.2)'
form2='(I10, 1X, A10, 1X, I10, 1X, I10, 1X, F10.2, 1X, F10.2, 1X, F10.2)'

    do i = 1, options%tot_cells
        do layer = 1, soil_db(cell(i)%soil_id)%num_layers

            h = soil(i)%lyr(layer)%h_
            pond = soil(i)%h_pond
            t = sum(soil(i)%lyr(layer)%h_t_24)
            e = sum(soil(i)%h_e_24)
            irr = h_irr_day(i)
            inf = sum(soil(i)%h_inf_24)
            perc = sum(soil(i)%lyr(layer)%h_perc_24)
            rain = weather%h_rain(dos, i)

            if (layer == 1) then
                write (io_units%out_bal, form1) dos, date, i, layer, h, perc, t, e, inf, irr, pond, rain
            else
                write (io_units%out_bal, form2) dos, date, i, layer, h, perc, t
            end if
        end do
    end do
    write (io_units%out_lyr_mm, *) &
    & soil(1)%lyr(1)%h_, soil(1)%lyr(2)%h_, soil(2)%lyr(1)%h_, soil(2)%lyr(2)%h_, &
    & soil(3)%lyr(1)%h_, soil(3)%lyr(2)%h_, date
end subroutine write_daily_outputs

subroutine print_iterations_log(i, h_new, h_old, h_og, h_perc, h_t, h_e, h_inf_pond, h_rain, date)
    character(len=10) :: date
    integer :: i
    real(rk) :: h_new, h_old, h_og, h_perc, h_t, h_e, h_inf_pond, h_rain
    write(io_units%iterations_log,                                                                 &
    &'(A,",",I0,",",F10.4,",",F10.4,",",F10.4,",",F10.4,",",F10.4,",",F10.4,",",F10.4,",",F10.4)') &
    & date, i, h_new, h_old, h_og, h_perc, h_t, h_e, h_inf_pond, h_rain
end subroutine print_iterations_log

end module mod_output