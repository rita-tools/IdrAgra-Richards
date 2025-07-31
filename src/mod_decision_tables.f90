module mod_decision_tables
use mod_utility, only: rk, pause_and_stop
use mod_databases, only: soil_db, crop_db
implicit none
private
public :: consult_dtbl

type decision_table
    character (len=25) :: name = ""                                 ! name of the decision table
    type (conditions_var), dimension(:), allocatable :: cond        ! conditions
    character(len=25), dimension(:,:), allocatable :: alt           ! condition alternatives
    type (actions_var), dimension(:), allocatable :: act            ! actions
    character(len=1), dimension(:,:), allocatable :: act_outcomes   ! action outcomes ("y" to perform action; "n" to not perform)
    character(len=1), dimension(:), allocatable :: act_hit          ! "y" if all condition alternatives (rules) are met; "n" if not
end type decision_table

type conditions_var
    character(len=25) :: var = ""       ! condition variable (ie volume, flow, sw, time, etc)
    character(len=25) :: ob = ""        ! object variable (ie res, hru, canal, etc)
    integer :: ob_num = 0               ! object number
    character(len=25) :: lim_var = ""   ! limit variable (ie evol, pvol, fc, ul, etc)
    character(len=25) :: lim_op = ""    ! limit operator (*,+,-)
end type conditions_var

type actions_var
    character(len=25) :: typ = ""       ! type of action (ie reservoir release, irrigate, fertilize, etc)
    character(len=25) :: ob = ""        ! object variable (ie res, hru, canal, etc)
    integer :: ob_num = 0               ! object number
    character(len=25) :: name = ""      ! name of action
    character(len=40) :: option = ""    ! action option - specific to type of action (ie for reservoir, option to
                                        ! input rate, days of drawdown, weir equation pointer, etc
    real :: const = 0.                  ! constant used for rate, days, etc
    real :: const2 = 1                  ! additional constant used for rate, days, etc
end type actions_var

type(decision_table), allocatable :: dtbls(:) ! global at the module level

! NOTE: in the context of decision tables, arguments are always real(rk) values. 
! Integers and booleans are converted to real(rk) before being passed to the decision table.
! Booleans are converted to 0.0 (false) and 1.0 (true).
! The same conversion is to be applied to the output of the decision table.
contains

subroutine import_decision_tables(filename)
    character(len=*), intent(in) :: filename

    ! Open the decision tables file(s) and read decision tables

    ! Allocate dtbls based on the number of tables found in the file(s)

    ! Populate the dtbls array with the tables' data (name, conditions, alternatives, and actions)
end subroutine import_decision_tables

subroutine consult_dtbl(name, arguments, decision_bool, decision_amount, c_id, s_id)
    character(len=*), intent(in) :: name
    real(rk), dimension(:), intent(in) :: arguments
    integer, optional, intent(in) :: s_id              ! Soil id (might be needed for some decisions, e.g. looking up the vol. water content at field capacity)
    integer, optional, intent(in) :: c_id              ! Crop id (might be needed for some decisions, e.g. looking up crop parameters))
    logical, intent(out) :: decision_bool              ! yes/no decision - always returned
    real(rk), optional, intent(out) :: decision_amount ! numeric decision - optional for certain decisions (e.g. if irrigate == .true., decide irrigation amount)

    logical, allocatable :: conditions_outcomes(:,:)   ! Stores the outcome of each condition. 
    integer :: t, i, j, kword_idx
    logical :: decided
    type(decision_table) :: table

    ! look for decision table with name "name" in dtbls(:) array
    t = findloc(dtbls%name, name, dim=1)
    if (t == 0) then
        print *, "Error: Decision table named", name, "not found. Is it present in the decision tables file?"
        call pause_and_stop()
    end if
    table = dtbls(t)


    call keywords_to_real_values(table%keywords, keywords_values)
                                  ! Decision tables files contains some keywords, usually parameters - e.g. fc refers to field capacity.
                                  ! A condition might require to check an argument against a keyword - e.g. check if h_soil > fc, or if DOY < maxHarvestDate.
                                  ! All the keywords used in decision table x are stored in the table%keywords(:).
                                  ! This subroutine fills the keywords_values(:) array, whose order matches the other one.
                                  ! For instance: table%keywords(3) = 'SowingDate_min' --> keywords_values(3) = crop_db(c_id)%sow_date_min
                                  ! The values used are always real - if a keyword is boolean, it will be either 1.0 (true) or 0.0 (false)
                                  ! In both arrays, entries are indexed by the order in which they are encountered when reading the decision table.
                                  ! Whitin this subroutine, whenever a condition includes a non-numerical value,
                                  ! it is interpreded as keywords_values(kword_idx) and kword_idx is increased by 1.
    kword_idx = 1
    decided = .false.

    ! Compare arguments with conditions indicated on the table
    ! NOTE: assumes that the arguments are the same size and order as the conditions!!!! And since arguments order is hard-coded, the user must keep the table structure fixed
    do j = 1, size(table%alternatives)
        do i = 1, size(table%cond)
            call compare_condition(arguments(i), table%cond(i;j), keywords_values, kword_idx, outcomes(i,j))
        end do
        ! checks if all conditions for alternative j are respected (--> outcomes(:,j) == .true.)
        if (all(outcomes(:,j) == .true.)) then
            decision_bool = table%alternatives(j)%decision_bool
            decided = .true.
            exit ! exits the loop when it decides on an alternative
        end if
    end do

    if (.not. decided) then
        print *, "Error - couldn't decide on an alternative when reading decision table named", name
        print *, "        Here is the list of arguments received: ", arguments(:)
        call pause_and_stop()
    end if
end subroutine consult_dtbl

subroutine keywords_to_real_values(keywords, s_id, c_id, values)
    character(len=32), intent(in) :: keywords(:)
    integer, intent(in) :: s_id, c_id
    real(rk), allocatable, intent(out) :: values(:)

    allocate(values(size(keywords)))
    do i = 1, size(keywords)
        select case trim(keywords(i))
            case('fc1')
                values(i) = soil_db(s_id)%t_fc(1) * soil_db(s_id)%thickness(1)
            case('SowDateMin')
                values(i) = crop_db(c_id)%sow_date_min
            ...
        end select
    end do
end subroutine keywords_to_real_values