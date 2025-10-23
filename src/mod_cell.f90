module mod_cell
use mod_utility, only: rk, no_value_i
use mod_logger, only: loge, logw, logi
implicit none
private
public :: cell_information

type cell_information
    integer :: soil_id_normal           ! Used to look up soil_db (soil parameters are indexed accordingly)
    integer :: landuse_id               ! Used to look up crop_list, which is then used to build crop_ts%crop_id
    integer :: district_id              ! not yet implemented. todo.
    integer :: irr_method               ! 1=Surface, 2=Sprinkler, 3=Micro, 4=Flood. Used to look up irr_db
    real(rk) :: slope                   ! [m/m]
    real(rk) :: latitude                ! [?]
    real(rk) :: altitude                ! [m]
    integer :: soil_id_paddy = no_value_i
    logical :: use_paddy = .false.
    contains
    procedure, pass(cell_info) :: soil_id => cell_information_active_soil_id ! The more verbose alias helps to highlight that the function is bound to type "cell_information"
end type

contains

! Chooses which soil id to use based on whether the cell is an active paddy or not
! Being elemental, it can also be used on arrays of cell_information (in that case, returns an array of integers)
pure elemental function cell_information_active_soil_id(cell_info) result(active_id)
    class(cell_information), intent(in) :: cell_info
    integer :: active_id

    active_id = merge(cell_info%soil_id_paddy, cell_info%soil_id_normal,              &
                     & cell_info%use_paddy .and. cell_info%soil_id_paddy /= no_value_i)
end function cell_information_active_soil_id

end module mod_cell
