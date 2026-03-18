module mod_soil
    use mod_utility, only: rk, lower_case, no_value
    use mod_databases, only: soil_db
    use mod_logger, only: logi, logw, loge
    implicit none
    private
    public :: soil_layer_status, soil_status, lyr_depth_mm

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

! todo: improve performance?
! Calculates the total depth (m) of a soil layer at its top/bottom/center
function lyr_depth_mm(s_id, lyr_n, which) result(z_m)
    integer, intent(in) :: s_id, lyr_n
    character(len=*), intent(in) :: which
    real(rk) :: z_m

    real(rk) :: z_top, z_bot
    integer :: k

    ! --- bottom depth ---
    z_bot = 0._rk
    do k = 1, lyr_n
        z_bot = z_bot + soil_db(s_id)%thickness(k)
    end do

    ! --- top depth ---
    z_top = z_bot - soil_db(s_id)%thickness(lyr_n)

    select case (trim(lower_case(which)))
    case ("bottom", "bot", "b")
        z_m = z_bot
    case ("top", "t")
        z_m = z_top
    case ("center", "centre", "mid", "middle", "c")
        z_m = 0.5_rk * (z_top + z_bot)
    case default
        call loge("layer_depth_m: invalid 'which' = '" // trim(which) // "'")
        z_m = no_value
    end select
end function lyr_depth_mm

end module mod_soil