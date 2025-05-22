module mod_irrigation
use mod_utility, only: rk
use mod_initialization, only: irr_db, soil_layer_status, soil_db, options
implicit none
private
public :: calculate_daily_irrigation

contains

! Should this be called before or within solve_cell_balance()?
! Call should only happen 'if (options%sim_mode /= 0)'
function calculate_daily_irrigation(method, lyr, date, s_id, p) result(h_irr)
    integer, intent(in) :: method, s_id
    real(rk), intent(in) :: p
    character(len=10), intent(in) :: date
    type(soil_layer_status), intent(in) :: lyr(:)
    real(rk), dimension(24) :: h_irr
    real(rk) :: h_mean, t_fc_av, t_wp_av, h_threshold, h_irr_day, raw_av, thickness, h_wp_av, h_fc, raw_lyr_1, raw_lyr_2, h_th_v2
    integer :: i
    h_irr_day = 0; thickness = 0
    if (options%sim_mode == 4) then ! avoids unnecessary calculations
        h_irr = read_fixed_amount(date) * irr_db(method)%irrig_hours
    else
        h_mean = 0; t_fc_av = 0; t_wp_av = 0; h_threshold = 0; thickness = 0
        do i = 1, size(lyr)
            if (lyr(i)%et_frac > 0) then    ! using k_expl and et_frac here means irrigation will be 0 when root_depth is 0 (i.e. crop is present).
                                            ! todo: are there any scenarios in which this is not a good thing?
                h_mean = h_mean + lyr(i)%h_ * lyr(i)%et_frac
                t_fc_av = t_fc_av + soil_db(s_id)%t_fc(i) * lyr(i)%et_frac
                t_wp_av = t_wp_av + soil_db(s_id)%t_wp(i) * lyr(i)%et_frac
                thickness = thickness + soil_db(s_id)%thickness(i) * lyr(i)%k_expl
            end if
        end do
        h_wp_av = t_wp_av * thickness
        raw_av = (t_fc_av - t_wp_av) * thickness * p
        select case (options%sim_mode)
            case (1) ! "Need" mode: restore field capacity
                h_threshold = h_wp_av + raw_av * irr_db(method)%trigger
raw_lyr_1 = (soil_db(s_id)%t_fc(1) * soil_db(s_id)%thickness(1) - soil_db(s_id)%t_wp(1) * soil_db(s_id)%thickness(1)) * p
raw_lyr_2 = (soil_db(s_id)%t_fc(2) * soil_db(s_id)%thickness(2) - soil_db(s_id)%t_wp(2) * soil_db(s_id)%thickness(2)) * p
h_th_v2 = (soil_db(s_id)%t_fc(1) * soil_db(s_id)%thickness(1) - raw_lyr_1 * irr_db(method)%trigger) * lyr(1)%et_frac + &
&         (soil_db(s_id)%t_fc(2) * soil_db(s_id)%thickness(2) - raw_lyr_2 * irr_db(method)%trigger) * lyr(2)%et_frac
! todo: threshold v2 and v3 values diverge more than expected.
! Understand the problem with v3 or find a way to implement v2 with a generalizable number of layers
                do i = 1, size(lyr)
                    if (lyr(i)%et_frac > 0) then
                        h_fc = soil_db(s_id)%t_fc(i) * soil_db(s_id)%thickness(i)
                        h_irr_day = h_irr_day + max(0.0, (h_fc - lyr(i)%h_) / irr_db(method)%eff)
                    end if
                end do
            case default
                print *, "Invalid/unimplemented simulation mode. Program will terminate" !todo: implement more simulation modes
                stop
        end select
        if (h_mean < h_th_v2) then
            h_irr = h_irr_day * irr_db(method)%irrig_hours
        else
            h_irr = 0
        end if
    end if
    if (irr_db(method)%above_canopy) call intercept_irrigation()
end function

! todo: implement reading from file (or from db that was copied at the start of the simulation?)
function read_fixed_amount(irrig_date) result(h_irrig_amount)
    character(len=10), intent(in) :: irrig_date
    real(rk) :: h_irrig_amount
    print *, irrig_date ! placeholder to avoid uninitialized warning
    h_irrig_amount = 50
end function

subroutine intercept_irrigation()
    print *, "Hello from intercept_irrigation(). How to deal with this? Maybe switches a flag that is used in interception model"
end subroutine

end module mod_irrigation