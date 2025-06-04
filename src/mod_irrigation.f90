module mod_irrigation
use mod_utility, only: rk, itoa
use mod_initialization, only: soil_layer_status, options, irr_schedule
use mod_databases, only: irr_db, soil_db
implicit none
private
public :: calculate_daily_irrigation

contains

! Should this be called before or within solve_cell_balance()?
! Call should only happen 'if (options%sim_mode /= 0)'
function calculate_daily_irrigation(method, lyr, date, s_id, p) result(h_irr_day)
    integer, intent(in) :: method, s_id
    real(rk), intent(in) :: p
    character(len=10), intent(in) :: date
    type(soil_layer_status), intent(in) :: lyr(:)
    real(rk) :: h_mean, h_threshold, h_irr_day, h_fc_lyr, h_wp_lyr, raw_lyr
    integer :: i, schedule_num
    h_irr_day = 0.0; h_mean = 0.0; h_threshold = 0.0
    ! calculates the average water content throughout the profile
    do i = 1, size(lyr)
        h_mean = h_mean + lyr(i)%h_ * lyr(i)%et_frac
    end do

    ! according to the simulation mode, calculates:
    !   1) h_threshold: if soil water content drops below this value, irrigation is triggered
    !   2) h_irr_day: in the case irrigation is triggered, this value represents the daily irrigation amount
    select case (options%sim_mode)
        case (0) ! "No-irrigation" mode
            h_threshold = 0.0
        case (1) ! "Need" mode: restores field capacity when a certain fraction of RAW is depleted
            do i = 1, size(lyr)
                h_fc_lyr = soil_db(s_id)%t_fc(i) * soil_db(s_id)%thickness(i)
                h_wp_lyr = soil_db(s_id)%t_wp(i) * soil_db(s_id)%thickness(i)
                raw_lyr = (h_fc_lyr - h_wp_lyr) * p
                h_threshold = h_threshold + (h_fc_lyr - raw_lyr * irr_db(method)%trigger) * lyr(i)%et_frac
                h_irr_day = h_irr_day + max(0.0, (h_fc_lyr - lyr(i)%h_) / irr_db(method)%eff)
            end do
        case (4) ! "Scheduled" mode: date and amount of each irrigation event are read in input. Method efficiency and current soil moisture are ignored.
            ! todo: check behaviour if no irrigations are scheduled
            schedule_num = findloc(irr_schedule%dates, date, dim=1) ! retrieves the ordinal number of the scheduled irrigation
            if (schedule_num /= 0) then
                h_irr_day = irr_schedule%h_irr(schedule_num) ! uses the ordinal number to get h_irr_day for that irrigation event
                h_threshold = 99999 ! --> irrigation is always triggered, regardless of h_mean
            else
                h_threshold = 0.0   ! --> irrigation is never triggered, regardless of h_mean
            end if
        case default !todo: implement more simulation modes
            print *, date, " - Warning: Invalid simulation mode (",trim(adjustl(itoa(options%sim_mode))),"). &
                   & Irrigation will not be triggered. Please change your simulation mode to either 1 (need) or 4 (scheduled)."
            h_threshold = 0.0
    end select

    if (h_mean >= h_threshold) h_irr_day = 0.0 ! Checks whether soil moisture is low enough to trigger the irrigation event
                                               ! if moisture IS NOT below the threshold, irrigation is not triggered --> h_irr_day is overwritten.

    if (s_id == 2 .and. h_irr_day > 0.0) then
        print *, date, h_mean, h_threshold, h_irr_day
    end if
end function

end module mod_irrigation