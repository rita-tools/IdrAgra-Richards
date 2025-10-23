! Temporary modules to hold types that where originally in mod_initialization but were needed in modules that must be loaded before it.
module mod_soil
    use mod_utility, only: rk, no_value_i, splice_real, append_real, itop, itoa, no_value
    use mod_logger, only: logi, logw, loge
    use mod_databases, only: soil_db, soil_properties_database, fill_missing_n_brooks
    use mod_settings, only: pars
    use mod_cell, only: cell_information
    implicit none
    private
    public :: soil_layer_status, soil_status, switch_paddy_condition

type soil_layer_status
    real(rk) :: h_                        ! current water content in the layer (mm)
    real(rk) :: k_expl                    ! fraction of the layer's thickness that is explored by roots
    real(rk) :: et_frac                   ! fraction of the total ET0 for the day that should be extracted from this layer
    real(rk), dimension(24) :: h_t_24     ! transpiration out of the layer in the last 24 hours ! todo: eventually move all fluxes (h_t, h_e, h_inf, h_perc, h_capil, h_runoff) somewhere else
    real(rk), dimension(24) :: h_perc_24  ! percolation out of the layer in the last 24 hours
    real(rk), dimension(24) :: h_capil_24 ! layer's capillary uptake in the last 24 hours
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



end module mod_soil