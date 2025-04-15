module mod_soilbalance
use mod_initialization, only: soil_layer_status, soil_status, options, soil_db
use mod_utility, only: sp
implicit none
private
public :: solve_cell_balance

contains
! todo cid (crop id) and sid (soil_id) should be passed to this function. 
! they could both be stored in a "cell" type, e.g. cell(:)
!                                                     %sid
!                                                     %cid ! or actually, cid is currently found in crop (cropcoeff output)
!                                                     %slope

! solves soil balance for a single cell in a single day
! gets called from mod_sim_loop, and all other subr
subroutine solve_cell_balance(                                     &
    &    h_rain, hum_min, wind, h_forecast,                        &  ! <-- weather
    &    h_et0, root_z, kcb, lai, height,                          &  ! <-- crop
    &    id, h_pond, fw, lyr, h_e_day, h_inf_day,                 &  ! <-- soil
    &    h_irr_day                                                 )  ! <-- other
    real(sp), intent(in) :: h_rain, h_et0, root_z, kcb, lai, hum_min, height, wind, h_forecast
    integer, intent(in) :: id
    real(sp), intent(inout) :: h_pond, fw
    type(soil_layer_status), intent(inout) :: lyr(:)
    real, dimension(24), intent(inout) :: h_irr_day, h_inf_day, h_e_day

    real(sp), dimension(24) :: h_et024
    real(sp), dimension(24) :: h_rain24
    integer :: lyr_n, hr, i
    real(sp) :: kc_max, tot_et, fe

    h_rain24 = to_hourly_rain(h_rain)
    h_et024 = to_hourly_et0(h_et0)

    ! daily part: calculates a few things at a daily time-step
    call distribute_et(root_z, id, lyr) ! sets lyr%k_expl and lyr%et_frac for each layer
    kc_max = fao56_eq72(wind, hum_min, height, kcb)
    fe = get_exposed_fraction(kc_max, kcb, height)

    hour_by_hour: do hr = 1, 24
    tot_et = sum([(lyr(i)%h_t_day, i=1,size(lyr))]) + sum(h_e_day) ! last 24 hours t + e. Used in calculate_stress()

        layer_by_layer: do lyr_n = 1, size(lyr)
            call solve_layer_balance (hr, lyr_n, h_rain24(hr), h_et024(hr), kcb, lai, fw, id, &
            & h_pond, lyr(lyr_n), kc_max, tot_et, h_e_day(hr), h_inf_day(hr), h_irr_day(hr), fe) ! todo order arguments properly
        end do layer_by_layer

    end do hour_by_hour
end subroutine solve_cell_balance

subroutine solve_layer_balance (hr, lyr_n, h_rain, h_et0, kcb, lai, fw, id, h_pond, lyr, kc_max, tot_et, & 
                               & h_e, h_inf, h_irr, fe)
    real(sp), intent(in) :: h_rain, h_et0, kcb, lai, kc_max, tot_et, fe
    integer, intent(in) :: id, lyr_n, hr
    real(sp), intent(inout) :: h_pond, h_inf, h_e, h_irr, fw
    type(soil_layer_status), intent(inout) :: lyr
    integer :: i
    real(sp) :: k_stress, h_t, h_et0_lyr
    real(sp), save :: h_perc  ! "save" attribute 
    if (lyr_n == 1) then
        fw = update_wet_fraction(fw, h_e, h_pond, h_rain, h_irr)
    else
        lyr%h_ = lyr%h_ + h_perc ! adds percolation from the previous layer
    end if
    h_et0_lyr = h_et0 * lyr%et_frac
    do i = 1, max(options%n_iterations, 1) ! todo: implement loop (now only works when n_iterations=1)
        if (lyr_n == 1) then    ! deals with ponding, infiltration, evaporation
            h_perc = 0.0
            if (h_pond > 0) then
                h_pond = h_pond + h_rain
                h_e = evaporate_pond(h_et0_lyr)
                h_inf = min(soil_db(id)%ksat(1), h_pond)
                if (h_inf < soil_db(id)%ksat(1)) then
                    h_inf = h_inf + infiltrate(h_rain, soil_db(id)%ksat(1), h_inf)
                end if
                h_pond = h_pond - h_inf
            else
                h_e = evaporate(kcb, lyr%h_, fe, fw, id, kc_max, h_et0)
                h_inf = infiltrate(h_rain, soil_db(id)%ksat(1))
            end if
        end if
        if (lyr%k_expl > 0) then
            k_stress = calculate_stress(lyr, id, lyr_n, tot_et) 
            h_t = h_et0_lyr * k_stress * kcb      ! From ET0 to actual transpiration
        else
            h_t = 0
        end if
        h_perc = percolate(lyr%h_, id, lyr_n)
        h_irr = 0.0

        lyr%h_ = lyr%h_ - h_t - h_perc
        if (lyr_n == 1) lyr%h_ = lyr%h_ + h_inf + h_irr - h_e ! only in the first layer
    end do
    lyr%h_t_day(hr) = h_t
    lyr%h_perc_day(hr) = h_perc
end subroutine solve_layer_balance

function update_wet_fraction(fw_old, h_e, h_pond, h_rain, h_irrig) result (fw_new)
    real(sp), intent(in) :: fw_old, h_e, h_pond, h_rain, h_irrig
    real(sp) :: fw_new
    !real(sp) :: t_res, t_sat, thickness
    !considers a 5mm thick evaporative sheet with same properties as 1st layer
    !thickness = 5.0 
    !t_sat = soil_db(id)%t_sat(1)
    !t_res = soil_db(id)%t_res(1)

    if (h_pond > 0 .or. h_rain > 0 .or. h_irrig > 0) then
        fw_new = 1.0
    else
        fw_new = max(0.0, fw_old - 0.02*fw_old)
    end if
end function update_wet_fraction

function infiltrate(h_rain, ksat, h_inf_pond) result (h_inf)
    real(sp), intent(in) :: h_rain, ksat
    real(sp), intent(in), optional :: h_inf_pond
    real(sp) :: h_inf
    if (present(h_inf_pond)) then
        h_inf = min(h_rain, ksat - h_inf_pond) ! if some water already infiltrated from pond
    else
        h_inf = min(h_rain, ksat)
        end if
end function infiltrate

! Brooks & Corey, 1966 - Properties of porous media affecting fluid flow
function percolate(h_, id, ly) result(h_perc)
    real(sp), intent(in) :: h_
    integer, intent(in) :: id, ly
    real(sp) :: h_perc, t_, thickness, t_sat, t_res, ksat

    thickness = soil_db(id)%thickness(ly)
    t_sat = soil_db(id)%t_sat(ly)
    t_res = soil_db(id)%t_res(ly)
    ksat = soil_db(id)%ksat(ly)

    t_ = h_ / (t_sat * thickness)

    if (t_ < t_res) then
        h_perc = 0.
    else if (t_ >= t_sat) then
        h_perc = ksat
    else
        h_perc = ksat * (((t_ - t_res) / (t_sat - t_res))**(options%param%brooks_fit))
    end if
end function percolate

function fao56_eq72(wind, hum_min, height, kcb) result(kc_max)
    real(sp), intent(in) :: wind, hum_min, height, kcb
    real(sp) :: Kc_max1, Kc_max2, kc_max
    Kc_max1 = 1.2 + (0.04 * (wind - 2) - 0.004 * (hum_min - 45)) * ((height / 3)**0.3)
    Kc_max2 = kcb + 0.05
    kc_max = max(Kc_max1, Kc_max2)
end function fao56_eq72

! estimates fe based on FAO56 approach
function get_exposed_fraction(kc_max, kcb, h) result(f_exposed)
    real(sp), intent(in) :: kc_max, kcb, h
    real(sp) :: f_exposed, kc_min, f_covered
    kc_min = options%param%kc_min
    f_covered = max(0.0, min(1.0, ((kcb - kc_min) / (kc_max - kc_min))**(1.0 + 0.5 * h))) !FAO 56 eq. 76 ! TODO check if 0-1 constraint is actually needed
    f_exposed = 1 - f_covered
end function get_exposed_fraction

function evaporate(kcb, h_, fe, fw, id, kc_max, h_et0) result(h_e)
    real(sp), intent(in) :: kcb, h_, kc_max, h_et0, fe, fw
    integer, intent(in) :: id
    real(sp) :: h_e, kr, t_fc, t_wp, thickness, ke, tew, rew, h_de, few, h_fc
    ! REW and TEW follow FAO 56 definition. They DO NOT represent the total water content at a certain humidity.
    ! To avoid confusion, here the "h_" prefix is omitted (as in FAO56), although in both cases the unit is mm of water.
    thickness = soil_db(id)%thickness(1)
    t_fc = soil_db(id)%t_fc(1)
    t_wp = soil_db(id)%t_wp(1)
    tew = (t_fc - 0.5*t_wp) * thickness
    rew = tew * 0.4 ! from idragra v2. todo: source?
    h_fc = t_fc * thickness

    if (h_ >= h_fc - rew) then
        kr = 1.0
    else if (h_ > h_fc - tew) then
        h_de = h_fc - h_ ! depletion from field capacity
        kr = (tew - h_de)/(tew - rew) ! FAO 56 eq. 74
        !old results use kr = (t_ - t_res) / (t_fc - t_res)
    else
        kr = 0.0
    end if
    few = min(fe, fw) ! FAO56 eq. 75
    ke = min(kr * (kc_max - kcb), few * kc_max) ! FAO56 eq. 71. few*kc_max represents a maximum due to energy balance.
    h_e = ke * h_et0
end function evaporate

! Tentative function for evaporation to be used when h_pond > 0. 
! Should soil evaporation and pond evaporation be stored separately?
function evaporate_pond(h_et0) result(h_e)
    real, intent(in) :: h_et0
    real(sp) :: h_e
    h_e = h_et0  ! TODO implement
end function evaporate_pond

function to_hourly_et0(h_et0) result(h_et0_24)
    real(sp), intent(in) :: h_et0
    real(sp), dimension(24) :: h_et0_24
    h_et0_24 = h_et0 / 24  ! todo: use a curve
end function to_hourly_et0

function to_hourly_rain(h_rain) result(h_rain_24)
    real(sp), intent(in) :: h_rain
    real(sp), dimension(24) :: h_rain_24
    h_rain_24 = h_rain / 24
end function to_hourly_rain

! For each layer, calculates:
    ! 1. the fraction of its thickness that is explored by the roots (lyr%k_expl)
    ! 2  the fraction of the daily ET that should be extracted from that layer (lyr%et_frac)
subroutine distribute_et(root_z_m, id, lyr)
    real(sp), intent(in) :: root_z_m
    integer, intent(in) :: id
    type(soil_layer_status), intent(inout) :: lyr(:)
    real(sp) :: root_z, depth, sum_w
    real(sp), allocatable :: w(:)
    integer :: i
    logical, save :: warned = .false.

    lyr(:)%k_expl = 0.0 ! resets k_expl for all layers
    root_z = root_z_m * 1000 ! m to mm

    if (root_z == 0.0) then
        lyr(:)%et_frac = 0.0
        return ! exits early if no crop is growing
    end if

    allocate(w(size(lyr)))
    w(:) = 0.0
    depth = 0.0
    sum_w = 0.0

    do i = 1, size(lyr)
        depth = depth + soil_db(id)%thickness(i)
        if (depth >= root_z) then
            lyr(i)%k_expl = 1.0 - (depth - root_z) / soil_db(id)%thickness(i) ! partly explored layer
        else
            lyr(i)%k_expl = 1                                                 ! fully explored layer(s)
        end if
        w(i) = get_weight(depth, soil_db(id)%thickness(i), lyr(i)%k_expl)
        sum_w = sum_w + w(i)
        if (depth >= root_z) exit
    end do
    if (depth < root_z .and. .not. warned) then
        print *, "Warning: root depth (", root_z, "mm) exceeds total soil depth (", depth,"mm) in cell ", id
        print *, "Root depth will be considered equal to soil depth while this situation last."
        warned = .true. ! prints warning only once per simulation, to keep terminal tidy
    end if
    do i = 1, size(lyr)
        lyr(i)%et_frac = w(i) / sum_w
    end do
    deallocate (w)
end subroutine distribute_et
! Used in distribute_et (above). Gives different layers different weights in ET distribution,
! , based on average depth (through root_distrib parameter), exploration fraction, and thickness
function get_weight(depth, thickness, k_expl) result(w)
    real(sp), intent(in) :: depth, thickness, k_expl
    real(sp) :: w, avg_lay_depth
    avg_lay_depth = depth - thickness / 2   ! depth of the layer's center
    w = exp(-options%param%root_distrib * sqrt(avg_lay_depth)) * thickness * k_expl
end function get_weight

! FAO 56 uses a single layer approach. Here:
!   - soil moisture refers to the single layer (e.g. max stress if below wilting point)
!   - ET refers to the entire profile (p (--> RAW) adjustment depends on crop status, which is influenced by all layers)
!TODO: should we allow other layers to compensate for layer-specific stress?
function calculate_stress(lyr, id, lyr_n, et_last_24h) result(k_stress)
    type(soil_layer_status), intent(in) :: lyr
    integer, intent(in) :: id, lyr_n
    real(sp), intent(in) :: et_last_24h
    real(sp) :: k_stress, dry_stress, wet_stress, t_fc, t_wp, raw, taw, p, thickness, t_sat, lay_depletion, h_fc

    t_sat = soil_db(id)%t_sat(lyr_n)
    t_fc = soil_db(id)%t_fc(lyr_n)
    t_wp = soil_db(id)%t_wp(lyr_n)
    thickness = soil_db(id)%thickness(lyr_n)
    p = options%param%p_raw + 0.04*(5.0 - et_last_24h) ! p adjustment (FAO 56 chapter 8)
                                                       ! (RAW decreases in hot-dry weather, i.e. when ET is higher)
    taw = (t_fc - t_wp) * thickness * lyr%k_expl ! FAO 56 eq. 82 re-elaborated to account for soil layers
    raw = max(0.1, min(0.8, p)) * taw            ! FAO 56 eq. 83 (max-min ensures 0.1<=p<=0.8 without modifying the value itself)
    if (lyr%h_ <= t_wp * thickness) then
        dry_stress = 0 ! max stress (no transpiration)
    else if (lyr%h_ >= t_fc * thickness - raw) then
        dry_stress = 1 ! no stress
    else
        h_fc = t_fc * thickness
        lay_depletion = (h_fc - lyr%h_) * lyr%k_expl
        dry_stress = (taw - lay_depletion) / (taw - raw) ! todo: how to deal with rice? FAO's p value refers to saturation instead of TAW
    end if
    wet_stress = 999  ! todo implement waterlogging stress
    k_stress = min (dry_stress, wet_stress)
end function calculate_stress

end module mod_soilbalance

! Dealing with hourly data
    ! 1. inizializzare l'array "h_rain" (normalmente griglia giorni/cella) mettendo in ogni campo un array 1d con 24 valori,
    ! , passandoli tutti alla subroutine del bilancio. Se options%hourly_data == .false., gli array vengono allocati a 1 valore anzichè 24
    ! Si potrebbe prevedere switch per ogni variabile meteo, se e.g. solo rain è in formato orario
    ! 2. ????

!###################################################

    ! converts rain and et0 data to hourly if they are not already
    ! ALTERNATIVA - SPOSTA A PRIMA DELLA CHIAMATA DI QUESTA FUNZIONE, dentro a una subroutine chiamata tramite un'interfaccia con function overloading
        ! in questo modo la funzione di bilancio riceve come argomento sempre un array (di 24 valori?)
!    if (options%hourly_data) then   ! options%hourly_data is a logical variable that is set to .true. if the input data is hourly
!        h_et0 = h_et0
!        h_rain = h_rain
!    else
!        h_rain24 = to_hourly_rain(h_rain)
!        h_et024 = to_hourly_et0(h_et0)
!    end if

!###################################################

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
