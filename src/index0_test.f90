program main
    implicit none
    integer, allocatable :: array(:)

    call define(array)
    print *, array(0)

    contains
    
    subroutine define(aa)
        integer, allocatable :: aa(:)
        allocate(aa(0:10))
        aa = 7
    end subroutine define

end program main