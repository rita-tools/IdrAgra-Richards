module mod_runoff
    use mod_utility, only: rk
    use mod_initialization, only: cn_table, soil_layer_status
    implicit none
    private
    public :: infiltrate, get_cn

contains

function infiltrate(h_rain, ksat, h_inf_pond) result(h_inf)
    real(rk), intent(in) :: h_rain, ksat
    real(rk), intent(in), optional :: h_inf_pond
    real(rk) :: h_inf
    if (present(h_inf_pond)) then
        h_inf = min(h_rain, ksat - h_inf_pond) ! if some water already infiltrated from pond
    else
        h_inf = min(h_rain, ksat)
        end if
end function infiltrate

function get_cn(soil, cover, condition, slope, lyr) result(cn_adj)
    integer, intent(in) :: soil, cover, condition
    real(rk), intent(in) :: slope
    type(soil_layer_status), intent(in) :: lyr
    integer :: cn
    real :: cn_adj
    cn = cn_table(soil, cover, condition)
    cn_adj = slope_adjustment(cn, slope)
    cn_adj = moisture_adjustment(cn_adj, lyr)
end function get_cn

function slope_adjustment(cn, slope) result(cn_adj)
    integer, intent(in) :: cn
    real(rk), intent(in) :: slope
    real(rk) :: cn_adj
    cn_adj = cn + 10 !todo
end function slope_adjustment

function moisture_adjustment(cn, lyr) result(cn_adj)
    real(rk), intent(in) :: cn
    type(soil_layer_status), intent(in) :: lyr
    real(rk) :: cn_adj
    cn_adj = cn - 5 !todo
end function moisture_adjustment

end module mod_runoff

!function calculate_runoff(rain, lyr) result(runoff)
!    real(sp), intent(in) :: rain
!    type(soil_layer_status), intent(in) :: lyr(:)
!    real(sp) :: runoff
!    real(sp) :: s, cn, init_abs  ! is cn always integer?

!    cn = get_cn()
!    s = 25.4 * (1000 / CN - 10)
!    init_abs = 0.2 * S
!    runoff = (rain - init_abs)**2 / (rain - init_abs + s)
!end function calculate_runoff
