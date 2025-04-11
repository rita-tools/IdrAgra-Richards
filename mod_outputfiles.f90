module mod_outputfiles
use mod_initialization, only: soil_status
use mod_utility, only: sp
implicit none
private
public :: print_outputs

contains
subroutine print_outputs(soil_stat)
    type(soil_status), intent(in) :: soil_stat(:)
    integer :: i, j
    print *, "Writing output files..."
    do i = 1, size(soil_stat)
        print *, "cell: ", trim(adjustl(itoa(i)))
        print *, "final pond height: ", soil_stat(i)%h_pond
        do j = 1, size(soil_stat(i)%lyr)
            print *, "final moisture in layer ", trim(adjustl(itoa(j))), ": ", soil_stat(i)%lyr(j)%h_
        end do  
    end do
end subroutine print_outputs

function itoa(value) result(str)
    integer, intent(in) :: value
    character(len=32) :: str
    write(str, '(I0)') value
end function itoa

function ftoa(value) result(str)
    real(sp), intent(in) :: value
    character(len=32) :: str
    write(str, '(F0.2)') value
end function ftoa

end module mod_outputfiles