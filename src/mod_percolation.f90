module mod_percolation
use mod_initialization, only: options
use mod_databases, only: soil_db
use mod_utility, only: rk
implicit none
private
public :: percolate

contains

! Brooks & Corey, 1966 - Properties of porous media affecting fluid flow
pure function percolate(h_, id, ly) result(h_perc)
    real(rk), intent(in) :: h_
    integer, intent(in) :: id, ly
    real(rk) :: h_perc, t_, thickness, t_sat, t_res, k_sat

    thickness = soil_db(id)%thickness(ly)
    t_sat = soil_db(id)%t_sat(ly)
    t_res = soil_db(id)%t_res(ly)
    k_sat = soil_db(id)%k_sat(ly)

    t_ = h_ / thickness

    if (t_ <= t_res) then
        h_perc = 0.0
    else if (t_ >= t_sat) then
        h_perc = k_sat
    else
        h_perc = k_sat * ((t_ - t_res) / (t_sat - t_res))**options%param%brooks_fit
    end if
end function percolate

! todo: implement capillary rise
! function capillary_rise() result(h_cap_rise)

end module mod_percolation