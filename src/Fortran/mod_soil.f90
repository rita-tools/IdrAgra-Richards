module mod_soil
    use mod_utility, only: rk
    use mod_databases, only: soil_db
    implicit none
    private
    public :: soil_layer_status, soil_status, layer_botm_depth_m

type soil_layer_status
    real(rk) :: h_                       ! current water content in the layer (mm)
    real(rk) :: k_expl                   ! fraction of the layer's thickness that is explored by roots
    real(rk) :: et_frac                  ! fraction of the total ET0 for the day that should be extracted from this layer
    real(rk), dimension(24) :: h_t_24    ! transpiration out of the layer in the last 24 hours ! todo: eventually move all fluxes (h_t, h_e, h_inf, h_perc, h_capil, h_runoff) somewhere else
    real(rk), dimension(24) :: h_perc_24 ! percolation out of the layer in the last 24 hours
    real(rk), dimension(24) :: h_capil_24  ! layer's capillary uptake in the last 24 hours
end type
type soil_status
    real(rk) :: h_pond                  ! ponding height (mm)
    real(rk) :: fw                      ! fraction of soil surface that is wet
    real(rk) :: fe                      ! fraction of soil surface that is exposed
    real(rk) :: t_average               ! average volumetric water content (theta) of the profile, weighted by et_frac
    real(rk), dimension(24) :: h_e_24   ! evaporation in the last 24 hours
    real(rk), dimension(24) :: h_inf_24 ! infiltration in the last 24 hours
    real(rk) :: h_runoff                ! Runoff in the current day
    type(soil_layer_status), allocatable :: lyr (:)
end type

contains

! Calculates the total depth (m) at the bottom of a soil layer
function layer_botm_depth_m(soil_id, lyr_number) result(tot_depth)
    integer, intent(in) :: soil_id, lyr_number
    real(rk) :: tot_depth
    integer :: lyr

    tot_depth = 0._rk
    do lyr = lyr_number, 1, -1
        tot_depth = tot_depth + soil_db(soil_id)%thickness(lyr) / 1000._rk ! from mm to m
    end do
end function layer_botm_depth_m

end module mod_soil