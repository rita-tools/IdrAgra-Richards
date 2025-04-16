module mod_percolation
    use mod_initialization, only: options, soil_db
    use mod_utility, only: kn
    implicit none
    private
    public :: percolate

contains

! Brooks & Corey, 1966 - Properties of porous media affecting fluid flow
function percolate(h_, id, ly) result(h_perc)
    real(kn), intent(in) :: h_
    integer, intent(in) :: id, ly
    real(kn) :: h_perc, t_, thickness, t_sat, t_res, ksat

    thickness = soil_db(id)%thickness(ly)
    t_sat = soil_db(id)%t_sat(ly)
    t_res = soil_db(id)%t_res(ly)
    ksat = soil_db(id)%k_sat(ly)

    t_ = h_ / (t_sat * thickness)

    if (t_ < t_res) then
        h_perc = 0.
    else if (t_ >= t_sat) then
        h_perc = ksat
    else
        h_perc = ksat * (((t_ - t_res) / (t_sat - t_res))**(options%param%brooks_fit))
    end if
end function percolate

end module mod_percolation