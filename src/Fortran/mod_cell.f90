module mod_cell
use mod_utility, only: rk
use mod_logger, only: loge, logw, logi
implicit none
private
public :: cell_information

type cell_information
    real(rk) :: area_m2   ! Cell area [m2]
    integer :: soil_id    ! Used to look up soil_db (soil parameters are indexed accordingly)
    integer :: landuse_id ! Used to look up crop_list, which is then used to build crop_ts%crop_id
    integer :: iu_id      ! Id of the irrigation unit this cell belongs to.
    integer :: irr_method ! Id of the irrigation method used in the cell. Used to look up irr_db
    integer, allocatable :: landuse_by_year(:)   ! Active landuse_id for each simulation year.
    integer, allocatable :: irr_method_by_year(:)! Active irr_method for each simulation year.
    real(rk), allocatable :: appl_eff_by_year(:) ! Active irrigation application efficiency for each simulation year.
    real(rk) :: slope     ! [m/m]
    real(rk) :: latitude  ! [?]
    real(rk) :: altitude  ! [m]
    real(rk) :: wtable_z  ! [m] current water table depth (positive downwards)
    real(rk) :: appl_eff  ! [-] irrigation application efficiency (0-1)
end type

end module mod_cell
