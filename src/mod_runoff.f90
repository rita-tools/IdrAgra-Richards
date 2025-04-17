module mod_runoff
    use mod_utility, only: rk
    implicit none
    private
    public :: infiltrate

contains

function infiltrate(h_rain, ksat, h_inf_pond) result (h_inf)
    real(rk), intent(in) :: h_rain, ksat
    real(rk), intent(in), optional :: h_inf_pond
    real(rk) :: h_inf
    if (present(h_inf_pond)) then
        h_inf = min(h_rain, ksat - h_inf_pond) ! if some water already infiltrated from pond
    else
        h_inf = min(h_rain, ksat)
        end if
end function infiltrate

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
