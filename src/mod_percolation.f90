module mod_percolation
use mod_databases, only: soil_db
use mod_utility, only: rk
implicit none
private
public :: percolate

contains

! Brooks & Corey, 1966 - Properties of porous media affecting fluid flow
function percolate(h_lyr, id, ly) result(h_perc)
    real(rk), intent(in) :: h_lyr
    integer, intent(in) :: id, ly

    real(rk) :: h_perc, t_lyr, thickness, t_sat, t_res, k_sat, n_brooks

    thickness = soil_db(id)%thickness(ly)
    t_sat = soil_db(id)%t_sat(ly)
    t_res = soil_db(id)%t_res(ly)
    k_sat = soil_db(id)%k_sat(ly)
    n_brooks = soil_db(id)%n_brooks(ly)

    t_lyr = h_lyr / thickness

    if (t_lyr <= t_res) then
        h_perc = 0.0
    else if (t_lyr >= t_sat) then
        h_perc = k_sat
    else
        h_perc = k_sat * ((t_lyr - t_res) / (t_sat - t_res))**n_brooks ! Note that using all h_ instead of all t_ would be mathematically equivalent
    end if
end function percolate

! todo: implement capillary rise
! function capillary_rise() result(h_cap_rise)

end module mod_percolation