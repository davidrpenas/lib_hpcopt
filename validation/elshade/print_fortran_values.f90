! The Fortran side of validation/elshade/compare.py, for the rows whose MATLAB
! side is a closed-form expression rather than the output of a MATLAB run: the
! sizes eLSHADE+ derives from the population size, the linear population size
! reduction, and the local-solver roulette weights.
!
! It calls the SHIPPED routines in src/method_module_fortran/eSS/
! common_functions.f90 -- shade_derived_sizes, shade_next_population_size,
! shade_update_roulette_weight and shade_normalise_weights -- so the numbers
! printed here are the numbers the two SHADE kernels run on. Everything these
! four routines need is a module the unit-test harness can already link
! (scattersearchtypes plus the C stubs in validation/test_nlc_stubs.c), which is
! why they were lifted into common_functions in the first place: shade.f90 and
! coshade.f90 cannot be linked into a unit test.
!
! Build and run (validation/run_all_tests.sh block 1e does this into a temp
! directory, against the shipped sources, and feeds the output to compare.py):
!
!   gcc -c validation/test_nlc_stubs.c
!   gfortran -std=legacy -cpp -o tpv \
!       src/method_module_fortran/eSS/scattersearchtypes.f90 \
!       src/method_module_fortran/eSS/common_functions.f90 \
!       validation/elshade/print_fortran_values.f90 test_nlc_stubs.o
!   ./tpv > validation/elshade/fortran_derived.txt
!
! The row names and the value order must match validation/elshade/matlab_ref.txt
! exactly: compare.py fails a row it has no reference for, and a reference row
! nothing here produces.
PROGRAM print_fortran_values
    USE iso_c_binding
    USE common_functions, ONLY: shade_derived_sizes, shade_next_population_size, &
                                shade_update_roulette_weight, shade_normalise_weights
    IMPLICIT NONE

    ! The LPSR rows: the B2 refset size shrinking towards the eLSHADE+ floor.
    INTEGER, PARAMETER :: NP0 = 2088, NPMIN = 4
    REAL(C_DOUBLE) :: w1, w2

    WRITE (*,'(A)') '# name v1 ... vk  (lib_hpcopt, common_functions.f90, printed by'
    WRITE (*,'(A)') '# validation/elshade/print_fortran_values.f90)'

    ! --- derived sizes: H, pbest_size, arch_size ---
    CALL emit_sizes('sizes_np8',   8)
    CALL emit_sizes('sizes_np40',  40)
    CALL emit_sizes('sizes_np2088', 2088)

    ! --- LPSR: the population size for a given fraction of the budget ---
    ! The fraction is fed through the TIME budget with maxtime = 1, and the
    ! evaluation budget is left at 0 so that it contributes nothing: the routine
    ! takes the larger of the two ratios, so one budget at zero reduces it to
    ! exactly the MATLAB branch, and the arithmetic in the fraction is the same
    ! on both eLSHADE+ branches anyway.
    CALL emit_lpsr('lpsr_frac000', REAL(0.00, C_DOUBLE))
    CALL emit_lpsr('lpsr_frac025', REAL(0.25, C_DOUBLE))
    CALL emit_lpsr('lpsr_frac050', REAL(0.50, C_DOUBLE))
    CALL emit_lpsr('lpsr_frac100', REAL(1.00, C_DOUBLE))

    ! --- roulette: the weight of the arm that just ran ---
    CALL emit_roulette('roulette_10_to_5',  REAL(10.0, C_DOUBLE), REAL(5.0, C_DOUBLE))
    CALL emit_roulette('roulette_10_to_10', REAL(10.0, C_DOUBLE), REAL(10.0, C_DOUBLE))
    CALL emit_roulette('roulette_100_to_1', REAL(100.0, C_DOUBLE), REAL(1.0, C_DOUBLE))
    CALL emit_roulette('roulette_10_to_0',  REAL(10.0, C_DOUBLE), REAL(0.0, C_DOUBLE))

    ! --- roulette: the renormalisation, both arms at the cap ---
    w1 = REAL(0.9, C_DOUBLE)
    w2 = REAL(0.9, C_DOUBLE)
    CALL shade_normalise_weights(w1, w2)
    WRITE (*,'(A,2(1X,ES24.17))') 'roulette_norm_09_09', w1, w2

CONTAINS

    SUBROUTINE emit_sizes(name, np)
        IMPLICIT NONE
        CHARACTER(LEN=*), INTENT(IN) :: name
        INTEGER, INTENT(IN) :: np
        INTEGER :: h, pbest, arch

        CALL shade_derived_sizes(np, h, pbest, arch)
        WRITE (*,'(A,3(1X,I0))') name, h, pbest, arch
    END SUBROUTINE emit_sizes

    SUBROUTINE emit_lpsr(name, frac)
        IMPLICIT NONE
        CHARACTER(LEN=*), INTENT(IN) :: name
        REAL(C_DOUBLE), INTENT(IN) :: frac
        INTEGER :: np

        np = shade_next_population_size(NP0, NPMIN, frac, REAL(1.0, C_DOUBLE), &
                                        0_C_LONG, 0_C_LONG_LONG)
        WRITE (*,'(A,1X,I0)') name, np
    END SUBROUTINE emit_lpsr

    SUBROUTINE emit_roulette(name, fbest_before, fbest_after)
        IMPLICIT NONE
        CHARACTER(LEN=*), INTENT(IN) :: name
        REAL(C_DOUBLE), INTENT(IN) :: fbest_before, fbest_after
        REAL(C_DOUBLE) :: w

        CALL shade_update_roulette_weight(w, fbest_before, fbest_after)
        WRITE (*,'(A,1X,ES24.17)') name, w
    END SUBROUTINE emit_roulette

END PROGRAM print_fortran_values
