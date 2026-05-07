module mod_interop_end
use mod_interop_init, only: soil
use mod_output, only: print_final_condition, close_output_files
use mod_solve_balance, only: print_timestep_usage_summary, print_nonconvergence_diagnostics
implicit none
private
public :: finalize_sim

contains

subroutine finalize_sim() bind(c, name = "finalize_sim")
    print *, ""
    call print_timestep_usage_summary()
    call print_nonconvergence_diagnostics()
    call close_output_files()
    call print_final_condition(soil)
    print *, ""
end subroutine

end module mod_interop_end
