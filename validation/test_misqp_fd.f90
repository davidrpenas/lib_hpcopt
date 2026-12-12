! misqp's finite-difference gradient, against a neighbour that cannot be
! evaluated.
!
! evaluate_gradient perturbs one coordinate at a time and divides:
!
!     df(i) = (feps - f) / epsa
!
! with epsa ~ 1e-7. When the perturbed point cannot be evaluated, feps is the
! non-evaluable sentinel this library uses everywhere -- DBL_MAX -- so that
! difference is 1.8e308 / 1e-7, which OVERFLOWS to +infinity. MISQP would take
! that for a derivative and step along it.
!
! There are two producers of that sentinel and the task made the second one
! common: a model the integrator cannot solve at the perturbed point, and the
! run-time budget guard REFUSING to evaluate it once <maxtime> is spent. misqp
! is the MINLP-only local solver and it evaluates straight from Fortran, so
! nothing between it and the objective catches the value.
!
! What this file pins, on the REAL evaluate_gradient extracted verbatim from
! misqp_interface.f90 by run_all_tests.sh:
!
!   1. An ordinary gradient is still computed, exactly. The objective is linear,
!      so the finite difference is the derivative.
!   2. A non-evaluable neighbour ends the gradient through ls_stop -- the same
!      path a spent budget already used, which the caller treats as "this local
!      search is over and its half-refreshed DF/DG are not to be used".
!   3. No component of DF is left non-finite.
!   4. The perturbed coordinate is put back, as it is on every other path.
!   5. At a point ON the upper bound the step is taken backwards: the
!      objective is never asked for a point outside [XL, XU], and the
!      one-sided difference the other way is still the derivative.
!   7. A box narrower than the step on both sides takes the larger room left
!      as the step, to the bound exactly, and a fixed parameter (lb == ub)
!      is not evaluated at all: derivative 0 (independent review, 2026-10-19;
!      x - epsa < XL used to reach the objective). Both helpers: the serial
!      one, and under -DOPENMP the one AMIGO problems take.
!   6. misqp_clamp_iterate, which RUN_MISQP applies to the iterate MISQP
!      hands back before evaluating it, puts a coordinate a few ulps outside
!      on its bound exactly and leaves one inside alone, bit for bit (on
!      AMIGO B2 the library left 27 of 116 variables 2 ulps below their
!      lower bounds: HPCOPT_CHECK_BOX, 2026-10-18).
!
!   gcc -c test_misqp_stubs.c
!   gfortran -std=legacy -cpp -o t scattersearchtypes.f90 common_functions.f90 \
!            test_misqp_fd.f90 test_misqp_stubs.o && ./t
!
!   run_all_tests.sh, block 1c
PROGRAM test_misqp_fd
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

    CALL run_case(0, 'an evaluable neighbourhood')
    CALL run_case(2, 'a neighbour that cannot be evaluated')
    CALL run_case_on_bound()
    CALL run_case_narrow(.FALSE.)
#ifdef OPENMP
    CALL run_case_narrow(.TRUE.)
#endif
    CALL run_case_clamp()

    WRITE (*,*)
    IF (failures == 0) THEN
        WRITE (*,'(A)') 'PASSED (0 failures)'
    ELSE
        WRITE (*,'(A,I0,A)') 'FAILED (', failures, ' failures)'
        CALL EXIT(1)
    END IF

CONTAINS

    ! The shipped gradient, extracted verbatim by run_all_tests.sh. A copy would
    ! stay green while the shipped one rotted -- the same reason
    ! check_stopping_criteria and misqp_exit_status are extracted.
#include "evaluate_gradient.inc"
#include "misqp_clamp_iterate.inc"
#include "misqp_fd_direction.inc"
#ifdef OPENMP
#include "evaluate_gradient_parallel.inc"
#endif

    SUBROUTINE run_case(fail_at, what)
        INTEGER, INTENT(IN) :: fail_at
        CHARACTER(LEN=*), INTENT(IN) :: what
        TYPE(problem) :: problem1
        TYPE(opts) :: opts1
        TYPE(C_PTR) :: exp1
        TYPE(C_FUNPTR) :: fitnessfunction, fobj_mysqp
        REAL(KIND=DP), DIMENSION(:), ALLOCATABLE :: x, g, df, row_sign
        REAL(KIND=DP), DIMENSION(:,:), ALLOCATABLE :: dg
        INTEGER, DIMENSION(:), ALLOCATABLE :: row_src
        REAL(KIND=DP) :: f, x2_before
        INTEGER(C_LONG) :: nfunc
        INTEGER :: ncont, m, neq, pass_misqp, ls_stop, nraw, i, fa
        LOGICAL :: finite_df

        exp1 = C_NULL_PTR
        fitnessfunction = C_NULL_FUNPTR
        fobj_mysqp = C_NULL_FUNPTR

        ALLOCATE(x(NC), g(1), df(NC), dg(1,NC), row_src(1), row_sign(1))
        ! A box the forward step stays inside: the gradient reads XU.
        ALLOCATE(problem1%XL(NC), problem1%XU(NC))
        problem1%XL = 0.0_DP
        problem1%XU = 10.0_DP
        x = REAL(1.0d0, KIND=DP)
        g = REAL(0.0d0, KIND=DP)
        ! A value no finite difference can produce, so that "the component was
        ! left alone" and "the component was computed" cannot be confused.
        df = REAL(-99.0d0, KIND=DP)
        dg = REAL(0.0d0, KIND=DP)
        row_src = 1
        row_sign = REAL(1.0d0, KIND=DP)

        ncont = NC
        m = 0
        neq = 0
        nraw = 1
        pass_misqp = 0
        nfunc = 0
        ls_stop = -1
        ! f(x) = 2*x1 + 3*x2 at x = (1,1)
        f = REAL(5.0d0, KIND=DP)
        x2_before = x(2)

        fa = fail_at
        CALL misqp_stub_reset(fa)

        CALL evaluate_gradient(problem1, exp1, opts1, x, f, g, ncont, nfunc, m, &
             df, dg, fobj_mysqp, pass_misqp, neq, fitnessfunction, ls_stop, &
             row_src, row_sign, nraw)

        IF (fail_at == 0) THEN
            CALL check(ls_stop == 0, what // ': the gradient is not stopped')
            CALL check(ABS(df(1) - REAL(2.0d0, KIND=DP)) < REAL(1.0d-4, KIND=DP), &
                what // ': df(1) is the derivative')
            CALL check(ABS(df(2) - REAL(3.0d0, KIND=DP)) < REAL(1.0d-4, KIND=DP), &
                what // ': df(2) is the derivative')
        ELSE
            CALL check(ls_stop == 1, &
                what // ': stops the gradient through ls_stop')
            CALL check(ABS(df(1) - REAL(2.0d0, KIND=DP)) < REAL(1.0d-4, KIND=DP), &
                what // ': the component before it is still the derivative')
            CALL check(df(2) == REAL(-99.0d0, KIND=DP), &
                what // ': the component it could not compute is left alone')
            CALL check(x(2) == x2_before, &
                what // ': and the perturbed coordinate is put back')
        END IF

        finite_df = .TRUE.
        DO i = 1, NC
            IF (evaluation_failed(df(i))) finite_df = .FALSE.
        END DO
        CALL check(finite_df, what // ': no component of DF is non-finite')

        DEALLOCATE(x, g, df, dg, row_src, row_sign)
    END SUBROUTINE run_case

    ! A point ON the upper bound: the forward step x + epsa would leave the box.
    ! The gradient must ask only for points inside it, and a backward difference
    ! of this linear objective is still the derivative.
    SUBROUTINE run_case_on_bound()
        TYPE(problem) :: problem1
        TYPE(opts) :: opts1
        TYPE(C_PTR) :: exp1
        TYPE(C_FUNPTR) :: fitnessfunction, fobj_mysqp
        REAL(KIND=DP), DIMENSION(:), ALLOCATABLE :: x, g, df, row_sign
        REAL(KIND=DP), DIMENSION(:,:), ALLOCATABLE :: dg
        INTEGER, DIMENSION(:), ALLOCATABLE :: row_src
        REAL(KIND=DP) :: f, umax(2)
        INTEGER(C_LONG) :: nfunc
        INTEGER :: ncont, m, neq, pass_misqp, ls_stop, nraw, fa

        exp1 = C_NULL_PTR; fitnessfunction = C_NULL_FUNPTR; fobj_mysqp = C_NULL_FUNPTR
        ALLOCATE(x(NC), g(1), df(NC), dg(1,NC), row_src(1), row_sign(1))
        ALLOCATE(problem1%XL(NC), problem1%XU(NC))
        problem1%XL = (/ 0.0_DP, 0.0_DP /)
        problem1%XU = (/ 1.0_DP, 4.0_DP /)
        x = problem1%XU
        f = 2.0_DP * x(1) + 3.0_DP * x(2)
        g = 0.0_DP; df = -99.0_DP; dg = 0.0_DP; row_src = 1; row_sign = 1.0_DP
        ncont = NC; m = 0; neq = 0; nraw = 1; pass_misqp = 0; nfunc = 0; ls_stop = -1; fa = 0
        CALL misqp_stub_reset(fa)
        CALL evaluate_gradient(problem1, exp1, opts1, x, f, g, ncont, nfunc, m, &
             df, dg, fobj_mysqp, pass_misqp, neq, fitnessfunction, ls_stop, &
             row_src, row_sign, nraw)
        CALL misqp_stub_max_u(umax)
        CALL check(ls_stop == 0, 'on the upper bound: the gradient is not stopped')
        CALL check(ALL(umax <= problem1%XU), 'on the upper bound: no point outside the box is evaluated')
        CALL check(ABS(df(1) - 2.0_DP) < 1.0d-4 .AND. ABS(df(2) - 3.0_DP) < 1.0d-4, &
             'on the upper bound: df is still the derivative')
        CALL check(ALL(x == problem1%XU), 'on the upper bound: x is put back')
    END SUBROUTINE run_case_on_bound

    ! A box narrower than the step: x1 = 1 + 2e-8 in [1, 1 + 5e-8], where the
    ! step epsa is 1e-7 -- neither x + epsa nor x - epsa is inside, so the step
    ! is the larger room (3e-8, up) to XU exactly. x2 is fixed (lb == ub == 4):
    ! no evaluation, derivative 0. One evaluation in all, inside the box.
    SUBROUTINE run_case_narrow(parallel)
        LOGICAL, INTENT(IN) :: parallel
        TYPE(problem) :: problem1
        TYPE(opts) :: opts1
        TYPE(C_PTR) :: exp1
        TYPE(C_FUNPTR) :: fitnessfunction, fobj_mysqp
        REAL(KIND=DP), DIMENSION(:), ALLOCATABLE :: x, g, df, row_sign
        REAL(KIND=DP), DIMENSION(:,:), ALLOCATABLE :: dg
        INTEGER, DIMENSION(:), ALLOCATABLE :: row_src
        REAL(KIND=DP) :: f, umax(2), umin(2), x0(2)
        INTEGER(C_LONG) :: nfunc
        INTEGER :: ncont, m, neq, pass_misqp, ls_stop, nraw, fa
        INTEGER(C_INT), EXTERNAL :: misqp_stub_calls
        CHARACTER(LEN=12) :: tag

        tag = MERGE('parallel: ', 'serial:   ', parallel)
        exp1 = C_NULL_PTR; fitnessfunction = C_NULL_FUNPTR; fobj_mysqp = C_NULL_FUNPTR
        ALLOCATE(x(NC), g(1), df(NC), dg(1,NC), row_src(1), row_sign(1))
        ALLOCATE(problem1%XL(NC), problem1%XU(NC))
        problem1%XL = (/ 1.0_DP, 4.0_DP /)
        problem1%XU = (/ 1.0_DP + 5.0d-8, 4.0_DP /)
        x = (/ 1.0_DP + 2.0d-8, 4.0_DP /)
        x0 = x
        f = 2.0_DP * x(1) + 3.0_DP * x(2)
        g = 0.0_DP; df = -99.0_DP; dg = -99.0_DP; row_src = 1; row_sign = 1.0_DP
        ncont = NC; m = 1; neq = 0; nraw = 1; pass_misqp = 0; nfunc = 0; ls_stop = -1; fa = 0
        CALL misqp_stub_reset(fa)
        if (parallel) then
#ifdef OPENMP
            CALL evaluate_gradient_parallel(problem1, exp1, opts1, x, f, g, ncont, nfunc, m, &
                 df, dg, fobj_mysqp, pass_misqp, neq, fitnessfunction, ls_stop, &
                 row_src, row_sign, nraw)
#endif
        else
            CALL evaluate_gradient(problem1, exp1, opts1, x, f, g, ncont, nfunc, m, &
                 df, dg, fobj_mysqp, pass_misqp, neq, fitnessfunction, ls_stop, &
                 row_src, row_sign, nraw)
        end if
        CALL misqp_stub_max_u(umax)
        CALL misqp_stub_min_u(umin)
        CALL check(ls_stop == 0, TRIM(tag) // ' narrow/fixed box: the gradient is not stopped')
        CALL check(ALL(umin >= problem1%XL) .AND. ALL(umax <= problem1%XU), &
             TRIM(tag) // ' narrow/fixed box: no point outside the box is evaluated')
        CALL check(ABS(df(1) - 2.0_DP) < 1.0d-4, TRIM(tag) // ' narrow box: df is still the derivative')
        CALL check(df(2) == 0.0_DP .AND. dg(1,2) == 0.0_DP, TRIM(tag) // ' fixed parameter: derivative 0')
        CALL check(misqp_stub_calls() == 1 .AND. nfunc == 1, &
             TRIM(tag) // ' fixed parameter: not evaluated (one evaluation in all)')
        CALL check(ALL(x == x0), TRIM(tag) // ' narrow/fixed box: x is put back')
    END SUBROUTINE run_case_narrow

    ! MISQP's iterate, a few ulps outside its box, goes back on the bounds; a
    ! coordinate inside is left alone, bit for bit. 0.0144 is the B2 bound the
    ! box checker caught MISQP 2 ulps below.
    SUBROUTINE run_case_clamp()
        REAL(KIND=DP), DIMENSION(4) :: x, xl, xu, x0
        xl = (/ 0.0144_DP, 0.0_DP, -5.0_DP, 1.0_DP /)
        xu = (/ 1.44_DP, 1.0d-7, 5.0_DP, 2.0_DP /)
        x = (/ NEAREST(NEAREST(xl(1), -1.0_DP), -1.0_DP), NEAREST(xu(2), 1.0_DP), &
               0.3_DP, NEAREST(xl(4), 1.0_DP) /)
        x0 = x
        CALL misqp_clamp_iterate(x, xl, xu)
        CALL check(x(1) == xl(1), 'clamp: 2 ulps below the lower bound -> the bound exactly')
        CALL check(x(2) == xu(2), 'clamp: 1 ulp above the upper bound -> the bound exactly')
        CALL check(x(3) == x0(3) .AND. x(4) == x0(4), 'clamp: a coordinate inside is untouched')
    END SUBROUTINE run_case_clamp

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

END PROGRAM test_misqp_fd
