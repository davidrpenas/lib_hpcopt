! misqp's finite-difference step at x = 0.
!
! evaluate_gradient and evaluate_gradient_parallel (misqp_interface.f90)
! difference coordinate i with
!
!     epsa = 1e-7 * max(1e-5, |x_i|)
!
! a relative step with an absolute floor of 1e-12. At x_i = 0 -- where a
! variable of the natural variant sits whenever its box holds 0 (B6, VEP,
! PLANG), and MISQP iterates sit on their bounds -- that is a step of 1e-12,
! next to which the objective's own noise (an ODE solve at its tolerances) is
! the derivative (negative-variable review, 2026-10-23). For a coordinate whose
! box holds 0 (XL <= 0 <= XU) and has a width W in (0, 1e10] the scale is now
! max(1e-5, |x_i|, 1e-2 W): 1e-9 W at 0. A box away from 0 (XL > 0, or XU < 0)
! keeps the old step, bit for bit (|x_i| >= min(|XL|, |XU|) > 0 there), and so
! does a width above 1e10 (PLANG's -1e24 sentinels, no scale).
!
! The REAL helpers, extracted verbatim by run_all_tests.sh (block 1zv) as block
! 1c extracts them for test_misqp_fd.f90, on the stubbed linear objective of
! test_misqp_stubs.c (f = 2 x1 + 3 x2, which records the largest coordinate it
! is asked for), serial and, under -DOPENMP, parallel:
!
!   1. x1 = 0 in [-2, 2]: the step is 1e-9 * 4 (it was 1e-12); df(1) is 2;
!   2. x1 = 0 in [0, 1]: the step is 1e-9 (it was 1e-12);
!   3. x2 = 0.5 in [0.1, 1] (XL > 0): the step is 1e-7 * 0.5, bit for bit;
!   4. x1 = 0 in [-1e24, 2] (a sentinel): the step is 1e-12, bit for bit;
!   5. x1 = -5e-3 in [-2, -1e-3] (a box below 0, XU < 0): the step is
!      1e-7 * 5e-3, bit for bit (a floor there would make it 2e-9);
!   6. x2 = 1e-3 in [1e-5, 1e3] (XL > 0, six decades wide): the step is
!      1e-7 * 1e-3, bit for bit (a floor there would make it 1e-6).
!
!   gcc -c test_misqp_stubs.c
!   gfortran -std=legacy -cpp -fopenmp -DOPENMP -o t scattersearchtypes.f90 \
!            common_functions.f90 test_misqp_step_zero.f90 test_misqp_stubs.o
PROGRAM test_misqp_step_zero
    USE iso_c_binding
    USE scattersearchtypes
    USE common_functions
#ifdef OPENMP
    USE omp_lib
#endif
    IMPLICIT NONE
    INTEGER, PARAMETER :: DP = SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)
    INTEGER, PARAMETER :: NC = 2
    INTEGER :: failures

    failures = 0
    CALL run_box(.FALSE.)
#ifdef OPENMP
    CALL run_box(.TRUE.)
#endif

    WRITE (*,*)
    IF (failures == 0) THEN
        WRITE (*,'(A)') 'PASSED (0 failures)'
    ELSE
        WRITE (*,'(A,I0,A)') 'FAILED (', failures, ' failures)'
        CALL EXIT(1)
    END IF

CONTAINS

#include "evaluate_gradient.inc"
#include "misqp_fd_direction.inc"
#ifdef OPENMP
#include "evaluate_gradient_parallel.inc"
#endif

    SUBROUTINE run_box(parallel)
        LOGICAL, INTENT(IN) :: parallel
        REAL(KIND=DP) :: umax(2), df(2), step1
        CHARACTER(LEN=10) :: tag
        CHARACTER(LEN=160) :: line

        tag = MERGE('parallel: ', 'serial:   ', parallel)

        ! 1 and 3: x = (0, 0.5) in [-2, 2] x [0.1, 1]
        CALL one_gradient(parallel, (/ -2.0_DP, 0.1_DP /), (/ 2.0_DP, 1.0_DP /), (/ 0.0_DP, 0.5_DP /), umax, df)
        step1 = umax(1)
        WRITE (line, '(A,ES10.3,A)') ' x1 = 0 in [-2, 2]: the step is 1e-9 * 4 (', step1, ')'
        CALL check(step1 == 1.0d-7 * (1.0d-2 * 4.0_DP), TRIM(tag) // TRIM(line))
        CALL check(ABS(df(1) - 2.0_DP) < 1.0d-6, TRIM(tag) // ' x1 = 0 in [-2, 2]: df(1) is the derivative')
        CALL check(umax(2) == 0.5_DP + 1.0d-7 * MAX(1.0d-5, 0.5_DP), &
                   TRIM(tag) // ' x2 = 0.5 in [0.1, 1] (XL > 0): the step is 1e-7 * 0.5, bit for bit')
        CALL check(ABS(df(2) - 3.0_DP) < 1.0d-6, TRIM(tag) // ' x2 = 0.5 in [0.1, 1]: df(2) is the derivative')

        ! 2: x1 = 0 in [0, 1]
        CALL one_gradient(parallel, (/ 0.0_DP, 0.1_DP /), (/ 1.0_DP, 1.0_DP /), (/ 0.0_DP, 0.5_DP /), umax, df)
        WRITE (line, '(A,ES10.3,A)') ' x1 = 0 in [0, 1]: the step is 1e-9 (', umax(1), ')'
        CALL check(umax(1) == 1.0d-7 * (1.0d-2 * 1.0_DP), TRIM(tag) // TRIM(line))

        ! 4: x1 = 0 in [-1e24, 2]
        CALL one_gradient(parallel, (/ -1.0d24, 0.1_DP /), (/ 2.0_DP, 1.0_DP /), (/ 0.0_DP, 0.5_DP /), umax, df)
        WRITE (line, '(A,ES10.3,A)') ' x1 = 0 in [-1e24, 2] (a sentinel): the step is 1e-12, bit for bit (', &
              umax(1), ')'
        CALL check(umax(1) == 1.0d-7 * MAX(1.0d-5, 0.0_DP), TRIM(tag) // TRIM(line))

        ! 5 and 6: x = (-5e-3, 1e-3) in [-2, -1e-3] x [1e-5, 1e3], boxes away from 0
        CALL one_gradient(parallel, (/ -2.0_DP, 1.0d-5 /), (/ -1.0d-3, 1.0d3 /), (/ -5.0d-3, 1.0d-3 /), umax, df)
        WRITE (line, '(A,ES10.3,A)') ' x1 = -5e-3 in [-2, -1e-3] (below 0): the step is 1e-7 * 5e-3, bit for bit (', &
              umax(1) + 5.0d-3, ')'
        CALL check(umax(1) == -5.0d-3 + 1.0d-7 * MAX(1.0d-5, 5.0d-3), TRIM(tag) // TRIM(line))
        WRITE (line, '(A,ES10.3,A)') ' x2 = 1e-3 in [1e-5, 1e3] (XL > 0, wide): the step is 1e-7 * 1e-3, bit for bit (', &
              umax(2) - 1.0d-3, ')'
        CALL check(umax(2) == 1.0d-3 + 1.0d-7 * MAX(1.0d-5, 1.0d-3), TRIM(tag) // TRIM(line))
    END SUBROUTINE run_box

    ! One gradient of f = 2 x1 + 3 x2 at x in [xl, xu]; umax: the largest value of each
    ! coordinate the objective was asked for (x_i + the forward step of coordinate i).
    SUBROUTINE one_gradient(parallel, xl, xu, x0, umax, dfo)
        LOGICAL, INTENT(IN) :: parallel
        REAL(KIND=DP), INTENT(IN) :: xl(2), xu(2), x0(2)
        REAL(KIND=DP), INTENT(OUT) :: umax(2), dfo(2)
        TYPE(problem) :: problem1
        TYPE(opts) :: opts1
        TYPE(C_PTR) :: exp1
        TYPE(C_FUNPTR) :: fitnessfunction, fobj_mysqp
        REAL(KIND=DP), DIMENSION(:), ALLOCATABLE :: x, g, df, row_sign
        REAL(KIND=DP), DIMENSION(:,:), ALLOCATABLE :: dg
        INTEGER, DIMENSION(:), ALLOCATABLE :: row_src
        REAL(KIND=DP) :: f
        INTEGER(C_LONG) :: nfunc
        INTEGER :: ncont, m, neq, pass_misqp, ls_stop, nraw, fa

        exp1 = C_NULL_PTR; fitnessfunction = C_NULL_FUNPTR; fobj_mysqp = C_NULL_FUNPTR
        ALLOCATE(x(NC), g(1), df(NC), dg(1,NC), row_src(1), row_sign(1))
        ALLOCATE(problem1%XL(NC), problem1%XU(NC))
        problem1%XL = xl
        problem1%XU = xu
        x = x0
        f = 2.0_DP * x(1) + 3.0_DP * x(2)
        g = 0.0_DP; df = -99.0_DP; dg = 0.0_DP; row_src = 1; row_sign = 1.0_DP
        ncont = NC; m = 0; neq = 0; nraw = 1; pass_misqp = 0; nfunc = 0; ls_stop = -1; fa = 0
        CALL misqp_stub_reset(fa)
        IF (parallel) THEN
#ifdef OPENMP
            CALL evaluate_gradient_parallel(problem1, exp1, opts1, x, f, g, ncont, nfunc, m, &
                 df, dg, fobj_mysqp, pass_misqp, neq, fitnessfunction, ls_stop, &
                 row_src, row_sign, nraw)
#endif
        ELSE
            CALL evaluate_gradient(problem1, exp1, opts1, x, f, g, ncont, nfunc, m, &
                 df, dg, fobj_mysqp, pass_misqp, neq, fitnessfunction, ls_stop, &
                 row_src, row_sign, nraw)
        END IF
        CALL misqp_stub_max_u(umax)
        dfo = df
        DEALLOCATE(x, g, df, dg, row_src, row_sign, problem1%XL, problem1%XU)
    END SUBROUTINE one_gradient

    SUBROUTINE check(cond, what)
        LOGICAL, INTENT(IN) :: cond
        CHARACTER(LEN=*), INTENT(IN) :: what
        IF (cond) THEN
            WRITE (*,'(A,A)') 'ok  : ', what
        ELSE
            WRITE (*,'(A,A)') 'FAIL: ', what
            failures = failures + 1
        END IF
    END SUBROUTINE check

END PROGRAM test_misqp_step_zero
