module mod_runoff
    use mod_utility, only: rk
    use mod_initialization, only: cn_table, soil_layer_status, soil_db, crop_db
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
        f_covered = min(1.0, lai/3.0) ! todo: consider using f_covered used in few calculation instead
                                      ! tried, tends to stabilize f_covered, keeping between 0.4 and 0.9.
                                      ! however it seems it overestimates covered fraction in low LAI, e.g. lai 0.8 -> f_covered 0.55
                                      ! also a few days have completely different results depending on method e.g. 0.05 vs 1. Probably LAI is safer.
        a = crop_db(c_id)%a_intercept
        h_intercept = a * lai * (1.0 - (1.0 / (1.0 + ((f_covered * h_above_canopy) /(a * lai)))))
    end if
end function

! calcuates the runoff amount for the day
function get_runoff(cn, h_rain) result(runoff)
    real(rk), intent(in) :: cn, h_rain
    real(rk) :: s, init_abs, runoff

    s = 25.4 * (1000.0/cn - 10.0)
    init_abs = 0.2 * s
    if (h_rain <= init_abs) then
        runoff = 0.0
    else
        runoff = ((h_rain - init_abs)**2) / (h_rain - init_abs + s)
    end if
end function get_runoff

! consults cn_table to get the CN value for the cell/day combination, 
! , and then adjusts it by slope, (phenology) and first layer's moisture.
function get_cn(s_id, c_id, lai, slope, h_, cn_input_pheno) result(cn_adj)
    integer, intent(in) :: s_id, c_id, cn_input_pheno
    real(rk), intent(in) :: lai, slope, h_
    integer :: group, class, condition
    real(rk) :: cn, cn_adj, dummy_please_remove_avoids_LAI_unused

    dummy_please_remove_avoids_LAI_unused = lai

    group = soil_db(s_id)%cn_group
    class = crop_db(c_id)%cn_class
    condition = 3 ! always good as in IdrAgrav2, temporarily. todo: implement condition based on LAI (below)
!    if (lai < crop_db(c_id)%lai_max * 1/3) then
!        condition = 1 ! poor
!    else if (lai <= crop_db(c_id)%lai_max * 2/3) then
!        if (cn_table(group, class, 2) /= 0) then
!            condition = 2 ! fair
!        else if (lai <= crop_db(c_id)%lai_max * 1/2) then
!            condition = 1 ! poor
!        end if
!    else 
!        condition = 3 ! good
!    end if

    cn = (cn_table(group, class, condition))

    cn_adj = adjust_by_slope(cn, slope)
    cn_adj = adjust_by_pheno(cn_adj, cn_table(group, 8, 3), cn_input_pheno) ! from IdrAgrav2; todo: remove after testing; use hydr. condition instead
    cn_adj = adjust_by_moisture(cn_adj, s_id, h_)
end function get_cn

! Adjusts cn depending on the slope of the cell. 
! This approach is implemented in EPIC, and is also suggested in the SWAT manual.
function adjust_by_slope(cn, slope) result(cn_adj) ! todo: are there any better equations for slope adjustment? Relying on cn3 feels weird 
    real(rk), intent(in) :: cn
    real(rk), intent(in) :: slope
    real(rk) :: cn3, cn_adj
    cn3 = cn * exp(0.00673*(100.0 - cn))
    cn_adj = ((cn3 - cn)/3.0)*(1.0 - 2.0*exp(-13.86*slope)) + cn
end function adjust_by_slope

! mirrors the IdrAgrav2 function. todo : after testing, change!
function adjust_by_pheno(cn, cn_residue, cn_input_pheno) result (cn_adj)
    real(rk), intent(in) :: cn
    integer, intent(in) :: cn_residue
    integer, intent(in) :: cn_input_pheno
    real(rk) :: cn_adj
    select case (cn_input_pheno)
        case (0); cn_adj=cn_residue      ! soil cover = 0 (bare soil)
        case (1); cn_adj=cn              ! soil cover = 1 (growing phase)   ! currently manually silenced by setting cn_input_pheno = 1
        case (2)                         ! soil cover = 2 (peak)
            cn_adj=2.0*cn - cn_residue
        case default
            print *, "Error in phenological parameters (CN)"
            cn_adj = cn_residue
    end select
end function adjust_by_pheno!

function adjust_by_moisture(cn, s_id, h_) result(cn_adj) ! mirrors the IdrAgrav2 function. todo: find original source
                                                         ! only difference from original code: moisture adjustment is now based on first layer's only
    real(rk), intent(in) :: cn, h_
    integer, intent(in) :: s_id
    real(rk) :: cn1, cn3, t_, t_fc, t_wp, t_sat, cn_adj, t_midway
    ! cn2 (here called just cn) is valid in average moisture condition
        ! cn1 is to be used for dry soil (~wilting point) --> more infiltration
        ! cn3 is to be used for wet soil (~field capacity) --> less infiltration
        ! cn1 and cn3 values are obtained empirically, so that cn3 > cn > cn1:
    cn1 = cn - ((20.0*(100.0 - cn))/(100.0 - cn + exp(2.533 - 0.0636*(100.0 - cn))))
    cn3 = cn * exp(0.00673*(100.0 - cn)) ! not the same as cn3 used earlier. Here cn is slope-adjusted, and cn3 is too.
    t_ = h_ / soil_db(s_id)%thickness(1)
    t_wp = soil_db(s_id)%t_wp(1)
    t_fc = soil_db(s_id)%t_fc(1)
    t_sat = soil_db(s_id)%t_sat(1)
    t_midway = t_wp + (2.0/3.0)*(t_fc - t_wp)

    if (t_ <= t_wp) then
        cn_adj = cn1
    else if (t_ < t_midway) then
        cn_adj = ((cn - cn1)/(t_midway - t_wp))*(t_ - t_wp) + cn1
    else if (t_ < t_fc) then
        cn_adj = ((cn3 - cn)/(t_fc - t_midway))*(t_ - t_midway) + cn
    else if (t_ < t_sat) then
        cn_adj = ((95.0 - cn3)/(t_sat - t_fc))*(t_ - t_fc) + cn3 ! when t_ = t_fc, cn_adj = cn3
    else !if (t_ >= t_sat) then
        cn_adj = 95.0 ! todo: change to 100? Note that for cn=90 and slope = 0.05, cn3 is already ~96, > 95
    end if 
end function adjust_by_moisture

end module mod_runoff