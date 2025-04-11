module mod_events
use mod_initialization, only: read_rasters
private
implicit none

type events_t    ! this could also work as a linked list! Especially because they are always accessed in order
    integer :: dos
    character(len=32) :: type
end type

contains

! temporary routine for testing. Actual subroutine should read from a file (date - event)
! are all events "global", or some only apply to certain cells(irrigation units)? How do we deal with this?
subroutine add_events()
    type(events_t), dimension(3) :: events ! size should be allocated on runtime (this is for testing)
    events(1) = (50, "irrigation")
    events(2) = 7, "sowing"
    events(3) = 365, "update rasters"
end subroutine add_events

subroutine check_events(dos)
    integer, intent(in) :: dos
    integer :: i
    
    do i = 1, 3
        if (events(i)%dos == dos) then
            call trigger_event(events(i)%event_type)
        end if
    end do
end subroutine check_events

subroutine trigger_event(event_type)
    character(len=*), intent(in) :: event_type
    select case (event_type)
    case ("sowing")
        call sowing_op()
    case ("irrigation")
        call irrigation_op()
    case ("update rasters")
        call read_rasters
    case default
        print *, "Unknown event: ", event_type
    end select
end subroutine trigger_event

end module mod_events