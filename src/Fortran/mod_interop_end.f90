module mod_interop_end
use mod_interop_init, only: soil
use mod_output, only: print_final_condition, close_output_files
implicit none
private
public :: finalize_sim

contains

subroutine finalize_sim() bind(c, name = "finalize_sim")
    print *, ""
    call close_output_files()
    call print_final_condition(soil)
    print *, ""
end subroutine

end module mod_interop_end
