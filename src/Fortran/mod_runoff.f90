module mod_runoff
use mod_utility, only: rk
use mod_soil, only: soil_layer_status
use mod_databases, only: soil_db, crop_db
implicit none
private
public :: calc_interception, get_cn, get_runoff, load_cn_table

integer :: cn_table(4, 9, 3)

contains

subroutine load_cn_table()

  !         (soil group, crop class, hydrologic condition)
    cn_table(:         , :         , :                   ) = 0

    ! todo: add bare soil and rice. Consider adding operations (e.g. residue management...)
    ! todo: some value differ from idragraV2

    ! ==== BARE SOIL (1) ====
!                     [A , B , C , D ]
    cn_table(:,1,1) = [77, 86, 91, 94]  ! Poor = fair = good; otherwise residue (class 8) can be considered fair and good condition for bare soil
    cn_table(:,1,2) = [77, 86, 91, 94]  ! Poor = fair = good; otherwise residue (class 8) can be considered fair and good condition for bare soil ! todo
    cn_table(:,1,3) = [77, 86, 91, 94]  ! Poor = fair = good; otherwise residue (class 8) can be considered fair and good condition for bare soil ! future

    ! ==== ROW CROPS (2) ====
    cn_table(:,2,1) = [72, 81, 88, 91]  ! Poor
    cn_table(:,2,3) = [67, 78, 85, 89]  ! Good

    ! ==== SMALL GRAINS (3) ====
    cn_table(:,3,1) = [65, 76, 84, 88]  ! Poor
    cn_table(:,3,3) = [63, 75, 83, 87]  ! Good

    ! ==== CLOSE-SEEDED LEGUMES (4) ====
    cn_table(:,4,1) = [66, 77, 85, 89]  ! Poor
    cn_table(:,4,3) = [58, 72, 81, 85]  ! Good

    ! ==== PASTURE/MEADOW (5) ====
    cn_table(:,5,1) = [68, 79, 86, 89]  ! Poor
    cn_table(:,5,2) = [49, 69, 79, 84]  ! Fair
    cn_table(:,5,3) = [39, 61, 74, 80]  ! Good

    ! ==== WOODS-GRASS COMBO (6) ====
    cn_table(:,6,1) = [57, 73, 82, 86]  ! Poor
    cn_table(:,6,2) = [43, 65, 76, 82]  ! Fair
    cn_table(:,6,3) = [32, 58, 72, 79]  ! Good

    ! ==== RICE PADDY (7) ====

    ! ==== RESIDUE (8) ====
    cn_table(:,8,1) = [76, 85, 90, 93]  ! Poor
    cn_table(:,8,3) = [74, 83, 88, 90]  ! Good

    ! ==== WOODS (9) ====
    cn_table(:,9,1) = [45, 66, 77, 83]  ! Poor
    cn_table(:,9,2) = [36, 60, 73, 79]  ! Fair
    cn_table(:,9,3) = [30, 55, 70, 77]  ! Good
!                     [A , B , C , D ]
end subroutine load_cn_table

! Calculates the amount of above canopy water (rain and/or irrigation) that is intercepted.
! References: Von Hoyningen-Hune (1983) and Braden (1985).
pure function calc_interception(h_above_canopy, lai, c_id) result(h_intercept)
    real(rk), intent(in) :: h_above_canopy, lai
    integer, intent(in) :: c_id
    real(rk) :: h_intercept, a, f_covered
    if (lai == 0 .or. h_above_canopy == 0) then
        h_intercept = 0.0
    else
        f_covered = min(1._rk, lai/3._rk) ! todo: consider moving to an interception model that uses fao's f_covered formula (already calculated in get_exposed_fraction)
        a = crop_db(c_id)%a_intercept
        h_intercept = a * lai * (1._rk- (1._rk/ (1._rk+ ((f_covered * h_above_canopy) /(a * lai)))))
    end if

    h_intercept = 0._rk ! todo: silenced for testing
end function

! calcuates the runoff amount for the day
pure function get_runoff(cn, h_rain) result(runoff)
    real(rk), intent(in) :: cn, h_rain
    real(rk) :: s, init_abs, runoff

    s = 25.4 * (1000._rk/cn - 10._rk)
    init_abs = 0.2 * s
    if (h_rain <= init_abs) then
        runoff = 0.0
    else
        runoff = ((h_rain - init_abs)**2) / (h_rain - init_abs + s)
    end if
    runoff = 0._rk ! todo: silenced for testing
end function get_runoff

! consults cn_table to get the CN value for the cell/day combination,
! , and then adjusts it by slope, (phenology) and first layer's moisture.
 pure function get_cn(s_id, c_id, slope, h_, cn_pheno) result(cn)
    integer, intent(in) :: s_id, c_id
    real(rk), intent(in) :: slope, h_, cn_pheno
    integer :: group, class, condition
    real(rk) :: cn

    ! gets the CN value from the table
    group = soil_db(s_id)%cn_group
    class = crop_db(c_id)%cn_class
    condition = 3 ! Currently silenced as always "good"; phenology is taken into account with cn_pheno instead (see adjust_by_pheno)
    cn = real(cn_table(group, class, condition), kind = rk)

    ! adjusts the tabulated value depending on local conditions
    cn = adjust_by_slope(cn, slope)
    cn = adjust_by_pheno(cn, adjust_by_slope(real(cn_table(group, 1, 3), kind = rk), slope), cn_pheno)
    cn = adjust_by_moisture(cn, s_id, h_)
end function get_cn

! Adjusts cn depending on the slope of the cell.
! This approach is implemented in EPIC, and is also suggested in the SWAT2012 manual.
pure function adjust_by_slope(cn, slope) result(cn_adj) ! todo: are there any better equations for slope adjustment? Relying on cn3 feels weird
    real(rk), intent(in) :: cn
    real(rk), intent(in) :: slope
    real(rk) :: cn3, cn_adj
    cn3 = cn * exp(0.00673_rk*(100._rk- cn))
    cn_adj = ((cn3 - cn)/3._rk)*(1._rk- 2._rk*exp(-13.86_rk*slope)) + cn
end function adjust_by_slope

! Mirrors the IdrAgrav2 function. todo : after testing, change! Shouldn't this be taken into account by hydr. condition?
pure function adjust_by_pheno(cn, cn_residue, cn_input_pheno) result (cn_adj)
    real(rk), intent(in) :: cn, cn_input_pheno
    real(rk), intent(in) :: cn_residue
    real(rk) :: cn_adj

    if (cn_input_pheno == 0._rk) then
        cn_adj = cn_residue ! soil cover = 0 (bare soil)
    else if (cn_input_pheno == 1._rk) then
        cn_adj = cn              ! soil cover = 1 (growing phase) ! currently manually silenced by setting cn_input_pheno = 1
    else if (cn_input_pheno == 2._rk) then ! soil cover = 2 (peak)
        cn_adj = 2._rk* cn - cn_residue
    else
        cn_adj = 100._rk! todo: this case should not happen, but since cn_pheno was changed from integer to real, it is needed for testing.
                        !       eventually move to a system that uses real numbers, so that cn_pheno can be treated in cropcoeff as lai or similar, with a continuous range.
    end if
end function adjust_by_pheno

! Mirrors the IdrAgrav2 function. todo: find original source
! Note: moisture adjustment is now based on first layer's only (v2 computed average moisture for all layers)
pure function adjust_by_moisture(cn, s_id, h_) result(cn_adj)
    real(rk), intent(in) :: cn, h_
    integer, intent(in) :: s_id
    real(rk) :: cn1, cn3, t_, t_fc, t_wp, t_sat, cn_adj, t_midway
    ! cn2 (here called just cn) is valid in average moisture condition
        ! cn1 is to be used for dry soil (~wilting point) --> more infiltration
        ! cn3 is to be used for wet soil (~field capacity)--> less infiltration
        ! cn1 and cn3 values are obtained empirically, so that cn3 > cn > cn1:
    cn1 = cn - ((20._rk*(100._rk- cn))/(100._rk- cn + exp(2.533_rk - 0.0636_rk*(100._rk- cn))))
    cn3 = cn * exp(0.00673_rk*(100._rk - cn)) ! not the same as cn3 used earlier. Here cn is slope-adjusted, and cn3 is too.
    t_ = h_ / soil_db(s_id)%thickness(1)
    t_wp = soil_db(s_id)%t_wp(1)
    t_fc = soil_db(s_id)%t_fc(1)
    t_sat = soil_db(s_id)%t_sat(1)
    t_midway = t_wp + (2.0/3._rk)*(t_fc - t_wp)

    if (t_ <= t_wp) then
        cn_adj = cn1
    else if (t_ < t_midway) then
        cn_adj = ((cn - cn1)/(t_midway - t_wp))*(t_ - t_wp) + cn1
    else if (t_ < t_fc) then
        cn_adj = ((cn3 - cn)/(t_fc - t_midway))*(t_ - t_midway) + cn
    else if (t_ < t_sat) then
        cn_adj = ((95._rk- cn3)/(t_sat - t_fc))*(t_ - t_fc) + cn3 ! when t_ = t_fc, cn_adj = cn3
    else !if (t_ >= t_sat) then
        cn_adj = 95._rk! todo: change to 100? Note that for cn=90 and slope = 0.05, cn3 is already ~96, > 95
    end if
end function adjust_by_moisture

end module mod_runoff
