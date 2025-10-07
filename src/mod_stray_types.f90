! Temporary modules to hold types that where originally in mod_initialization but were needed in modules that must be loaded before it.
module mod_stray_types
    use mod_utility, only: rk
    implicit none
    private
    public :: soil_layer_status, soil_status, cell_information

type cell_information
    integer :: soil_id                  ! Used to look up soil_db (soil parameters are indexed accordingly)
    integer :: landuse_id               ! Used to look up crop_list, which is then used to build crop_ts%crop_id
    integer :: district_id              ! not yet implemented. todo.
    integer :: irr_method               ! 1=Surface, 2=Sprinkler, 3=Micro, 4=Flood. Used to look up irr_db
    real(rk) :: slope                   ! [m/m]
    real(rk) :: latitude                ! [?]
    real(rk) :: altitude                ! [m]
end type

type soil_layer_status
    real(rk) :: h_                        ! current water content in the layer (mm)
    real(rk) :: k_expl                    ! fraction of the layer's thickness that is explored by roots
    real(rk) :: et_frac                   ! fraction of the total ET0 for the day that should be extracted from this layer
    real(rk), dimension(24) :: h_t_24     ! transpiration out of the layer in the last 24 hours ! todo: eventually move all fluxes (h_t, h_e, h_inf, h_perc, h_capil, h_runoff) somewhere else
    real(rk), dimension(24) :: h_perc_24  ! percolation out of the layer in the last 24 hours
    real(rk), dimension(24) :: h_capil_day! layer's capillary uptake in the last 24 hours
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

end module mod_stray_types