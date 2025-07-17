module mod_runoff
use mod_utility, only: rk
use mod_initialization, only: soil_layer_status
use mod_databases, only: soil_db, crop_db
use mod_cn_table, only: cn_table
implicit none
private
public :: calc_interception, get_cn, get_runoff

contains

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
end function get_runoff

! consults cn_table to get the CN value for the cell/day combination, 
! , and then adjusts it by slope, (phenology) and first layer's moisture.
 pure function get_cn(s_id, c_id, lai, slope, h_, cn_pheno) result(cn_adj)
    integer, intent(in) :: s_id, c_id
    real(rk), intent(in) :: lai, slope, h_, cn_pheno
    integer :: group, class, condition
    real(rk) :: cn, cn_adj, dummy_please_remove_avoids_LAI_unused

    dummy_please_remove_avoids_LAI_unused = lai
    ! gets the CN value from the table
    group = soil_db(s_id)%cn_group
    class = crop_db(c_id)%cn_class
    condition = 3 ! todo: condition is read in input as hydr_cond in v2 (geodata). Ask if the value is actually changed in big simulations or is constant (i.e. silenced).
    cn = real(cn_table(group, class, condition), kind = rk)

    ! adjusts the tabulated value depending on local conditions
    cn_adj = adjust_by_slope(cn, slope)
    cn_adj = adjust_by_pheno(cn_adj, cn_table(group, 8, 3), cn_pheno)
    cn_adj = adjust_by_moisture(cn_adj, s_id, h_)
end function get_cn

! Adjusts cn depending on the slope of the cell. 
! This approach is implemented in EPIC, and is also suggested in the SWAT manual.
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
    integer, intent(in) :: cn_residue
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