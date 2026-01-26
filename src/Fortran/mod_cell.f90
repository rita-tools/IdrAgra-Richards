module mod_cell
use mod_utility, only: rk, no_value_i
use mod_logger, only: loge, logw, logi
implicit none
private
public :: cell_information

type cell_information
    real(rk) :: area_m2                 ! Cell area [m2]
    integer :: soil_id                  ! Used to look up soil_db (soil parameters are indexed accordingly)
    integer :: landuse_id               ! Used to look up crop_list, which is then used to build crop_ts%crop_id
    integer :: district_id              ! not yet implemented. todo.
    integer :: irr_method               ! 1=Surface, 2=Sprinkler, 3=Micro, 4=Flood. Used to look up irr_db
    real(rk) :: slope                   ! [m/m]
    real(rk) :: latitude                ! [?]
    real(rk) :: altitude                ! [m]
    real(rk) :: wtable_z                ! [m] current water table depth (positive)
end type

end module mod_cell
