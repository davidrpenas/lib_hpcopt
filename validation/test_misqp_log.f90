! validation/test_misqp_log.f90 -- block 1na.
! misqp in the log variant differentiates in the method's coordinates. RUN_MISQP
! hands MISQP the method's point and box (problem1%XL/XU, the sampling box with
! <log_search> 1) and evaluates through callfitnessfunctionfortranopenmp2_, which
! applies E: so its finite-difference gradient (evaluate_gradient, extracted
! VERBATIM from misqp_interface.f90 with misqp_fd_direction) is the derivative of
! y -> f(E(y)) with no chain rule of its own. Driven here against the shipped
! evaluation entry, budget guard and sampling space (test_misqp_log_main.c builds
! the experiment and the objective): the gradient agrees with a central difference
! of f(E(y)) in y on a LOG, a shifted LOG and a LINEAR variable, every point the
! objective is handed is natural and in [lb, ub], and the natural variant still
! gives d f / d x.
MODULE tmisqplog
    USE iso_c_binding
    USE scattersearchtypes
    USE common_functions
    IMPLICIT NONE
    INTEGER, PARAMETER :: DP = SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)
CONTAINS
#include "evaluate_gradient.inc"
#include "misqp_fd_direction.inc"

    ! One gradient at y (method coordinates) on the method box [a, b]: df against
    ! ref (the central difference the C side computed), relative tolerance tol.
    SUBROUTINE misqp_log_case(exp1, ff, n, y, a, b, ref, tol, fails) BIND(C, NAME='misqp_log_case')
        TYPE(C_PTR), INTENT(INOUT) :: exp1
        TYPE(C_FUNPTR), INTENT(INOUT) :: ff
        INTEGER(C_INT), INTENT(IN) :: n
        REAL(C_DOUBLE), INTENT(IN) :: y(n), a(n), b(n), ref(n), tol
        INTEGER(C_INT), INTENT(OUT) :: fails
        TYPE(problem) :: problem1
        TYPE(opts) :: opts1
        TYPE(C_FUNPTR) :: fobj_mysqp
        REAL(KIND=DP), DIMENSION(:), ALLOCATABLE :: x, g, df, row_sign
        REAL(KIND=DP), DIMENSION(:,:), ALLOCATABLE :: dg
        INTEGER, DIMENSION(:), ALLOCATABLE :: row_src
        REAL(KIND=DP) :: f, callfitnessfunctionfortranopenmp2
        INTEGER(C_LONG) :: nfunc
        INTEGER :: ncont, m, neq, pass_misqp, ls_stop, nraw, i, nn

        fails = 0
        nn = n
        fobj_mysqp = C_NULL_FUNPTR
        ALLOCATE(x(nn), g(1), df(nn), dg(1,nn), row_src(1), row_sign(1))
        ALLOCATE(problem1%XL(nn), problem1%XU(nn))
        problem1%XL = a
        problem1%XU = b
        x = y
        g = 0.0_DP; df = -99.0_DP; dg = 0.0_DP; row_src = 1; row_sign = 1.0_DP
        ncont = nn; m = 0; neq = 0; nraw = 1; pass_misqp = 0; nfunc = 0; ls_stop = -1
        ! the starting evaluation RUN_MISQP makes before the gradient, through the same entry
        f = callfitnessfunctionfortranopenmp2(ff, exp1, x, g, 0)
        CALL evaluate_gradient(problem1, exp1, opts1, x, f, g, ncont, nfunc, m, &
             df, dg, fobj_mysqp, pass_misqp, neq, ff, ls_stop, row_src, row_sign, nraw)
        IF (ls_stop .NE. 0) THEN
            PRINT '(A,I0)', 'FAIL: misqp gradient: stopped, ls_stop = ', ls_stop
            fails = fails + 1
        END IF
        IF (nfunc .NE. nn) THEN
            PRINT '(A,I0,A,I0)', 'FAIL: misqp gradient: ', nfunc, ' evaluations, expected one per coordinate, ', nn
            fails = fails + 1
        END IF
        DO i = 1, nn
            IF (.NOT. (ABS(df(i) - ref(i)) .LE. tol * MAX(1.0_DP, ABS(ref(i))))) THEN
                PRINT '(A,I0,A,ES20.12,A,ES20.12)', 'FAIL: misqp gradient, coordinate ', i, ': ', df(i), &
                    ' -- a central difference of f(E(y)) in y says ', ref(i)
                fails = fails + 1
            END IF
            IF (.NOT. (x(i) .EQ. y(i))) THEN
                PRINT '(A,I0)', 'FAIL: misqp gradient: coordinate not put back: ', i
                fails = fails + 1
            END IF
        END DO
        DEALLOCATE(x, g, df, dg, row_src, row_sign)
    END SUBROUTINE misqp_log_case
END MODULE tmisqplog
