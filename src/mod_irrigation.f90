module mod_irrigation
use mod_utility, only: rk
use mod_initialization, only: irr_db, soil_layer_status, soil_db, options
implicit none
private
public :: calculate_daily_irrigation

contains

! Should this be called before or within solve_cell_balance()?
! Call should only happen 'if (options%sim_mode /= 0)'
function calculate_daily_irrigation(irr_method, lyr, date, s_id) result(h_irr)
    integer, intent(in) :: irr_method, s_id
    character(len=10), intent(in) :: date
    type(soil_layer_status), intent(in) :: lyr(:)
    real(rk), dimension(24) :: h_irr
    real(rk) :: h_, h_fc
    integer :: i
    h_irr = 0
    if (options%sim_mode == 4) then
        h_irr = read_fixed_amount(date)
    else
        h_ = 0; h_fc = 0
        do i = 1, size(lyr)
            h_ = h_ + lyr(i)%h_ * lyr(i)%et_frac 
            h_fc = h_fc + soil_db(s_id)%t_fc(i) * soil_db(s_id)%thickness(i) * lyr(i)%et_frac
        end do       
        select case (options%sim_mode)
            case (1) ! "Need" mode: restore field capacity
                if (h_ < h_fc) h_irr = (h_fc - h_)/24 !todo: implement working hours
            case (2)
                print *, "simulation mode 2 is not yet implemented!"
            case (3)
                print *, "simulation mode 3 is not yet implemented!"
        end select
    end if
    if (irr_db(irr_method)%above_canopy) call intercept_irrigation()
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