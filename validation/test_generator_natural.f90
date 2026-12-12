! validation/test_generator_natural.f90 -- block 1na.
! The generators draw in the sampling box and the map hands back natural points.
! create_init_solutions is extracted VERBATIM from scattersearchfunctions.f90
! (its module chain cannot be linked here) and runs on the real common_functions
! draws, the real sampling_space.c map and a scripted RNG (test_donor_stubs.c).
! Before natural coordinates it called converttonormal2, and this program did not
! link.
MODULE tgen
    USE iso_c_binding
    USE scattersearchtypes
    USE common_functions
    IMPLICIT NONE
CONTAINS
#include "create_init_solutions.inc"

    SUBROUTINE generator_case(exp1, nvar, ndiverse, lb, ub, fails) BIND(C, NAME='generator_case')
        TYPE(C_PTR), INTENT(INOUT) :: exp1
        INTEGER(C_INT), INTENT(IN) :: nvar, ndiverse
        REAL(C_DOUBLE), INTENT(IN) :: lb(nvar), ub(nvar)
        INTEGER(C_INT), INTENT(OUT) :: fails
        TYPE(opts) :: opts1
        REAL(C_DOUBLE), DIMENSION(:), ALLOCATABLE :: xl_log, xu_log
        REAL(C_DOUBLE), DIMENSION(:,:), ALLOCATABLE :: solutions
        INTEGER :: i, j, nv, ncol
        REAL(C_DOUBLE) :: frac, sh, tol

        nv = nvar
        fails = 0
        opts1%globaloptions%ndiverse = ndiverse
        ALLOCATE(xl_log(nv), xu_log(nv))
        CALL hpcopt_sampling_box(exp1, xl_log, xu_log, nv)
        CALL create_init_solutions(exp1, opts1, solutions, nv, xl_log, xu_log)
        ncol = SIZE(solutions, 2)
        IF (ncol .NE. ndiverse + 5) THEN
            PRINT '(A,I0,A,I0)', 'FAIL: ', ncol, ' points made, expected ', ndiverse + 5
            fails = fails + 1
        END IF
        DO j = 1, ncol
            DO i = 1, nv
                ! Inside [lb, ub] up to the rounding of exp(log(.)) -- the generators
                ! do not clamp -- with the bound test_sampling_space.c's edge_tol uses.
                sh = MERGE(1.0d0 - lb(i), 0.0d0, lb(i) .LT. 0.0d0)
                tol = 2.0d0 * EPSILON(1.0d0) * (1.0d0 + MAX(ABS(xl_log(i)), ABS(xu_log(i)))) * &
                      MAX(ABS(lb(i) + sh), ABS(ub(i) + sh))
                IF (.NOT. (solutions(i,j) .GE. lb(i) - tol .AND. solutions(i,j) .LE. ub(i) + tol)) THEN
                    PRINT '(A,I0,A,I0,A,ES24.16)', 'FAIL: point ', j, ' variable ', i, &
                        ' outside [lb, ub] by more than rounding: ', solutions(i,j)
                    fails = fails + 1
                END IF
            END DO
        END DO
        ! variable 2, B3's [0, 1e-7]: log-uniform over [eps, 1e-7] puts 42% of the
        ! points below 1e-12; a linear draw would put none there, the old inverted
        ! box all of them at the upper bound.
        frac = REAL(COUNT(solutions(2,:) .LT. 1.0d-12), C_DOUBLE) / ncol
        IF (ABS(frac - 0.4222d0) .GT. 0.05d0) THEN
            PRINT '(A,F6.3)', 'FAIL: [0, 1e-7] is not log-uniform; fraction below 1e-12 = ', frac
            fails = fails + 1
        END IF
        ! variable 3, [1e-3, 10]: log-uniform, half the points below sqrt(1e-3*10) = 0.1
        frac = REAL(COUNT(solutions(3,:) .LT. 0.1d0), C_DOUBLE) / ncol
        IF (ABS(frac - 0.5d0) .GT. 0.05d0) THEN
            PRINT '(A,F6.3)', 'FAIL: [1e-3, 10] is not log-uniform; fraction below 0.1 = ', frac
            fails = fails + 1
        END IF
    END SUBROUTINE generator_case

    ! <log_search> 1: the same generator, and
    ! every point STAYS where it was drawn, in the sampling box [xl_log, xu_log] up
    ! to the rounding of a + r (b - a) -- uniform there, so log-uniform once E maps
    ! it. Before G existed, the generators' map turned each draw into its natural
    ! point whatever the variant, and this case failed.
    SUBROUTINE generator_case_log(exp1, nvar, ndiverse, fails) BIND(C, NAME='generator_case_log')
        TYPE(C_PTR), INTENT(INOUT) :: exp1
        INTEGER(C_INT), INTENT(IN) :: nvar, ndiverse
        INTEGER(C_INT), INTENT(OUT) :: fails
        TYPE(opts) :: opts1
        REAL(C_DOUBLE), DIMENSION(:), ALLOCATABLE :: xl_log, xu_log
        REAL(C_DOUBLE), DIMENSION(:,:), ALLOCATABLE :: solutions
        INTEGER :: i, j, nv, ncol
        REAL(C_DOUBLE) :: frac, tol

        nv = nvar
        fails = 0
        opts1%globaloptions%ndiverse = ndiverse
        ALLOCATE(xl_log(nv), xu_log(nv))
        CALL hpcopt_sampling_box(exp1, xl_log, xu_log, nv)
        CALL create_init_solutions(exp1, opts1, solutions, nv, xl_log, xu_log)
        ncol = SIZE(solutions, 2)
        DO j = 1, ncol
            DO i = 1, nv
                tol = 2.0d0 * EPSILON(1.0d0) * MAX(ABS(xl_log(i)), ABS(xu_log(i)))
                IF (.NOT. (solutions(i,j) .GE. xl_log(i) - tol .AND. solutions(i,j) .LE. xu_log(i) + tol)) THEN
                    IF (fails .LT. 5) PRINT '(A,I0,A,I0,A,ES24.16,A,ES24.16,A,ES24.16,A)', 'FAIL: log variant, point ', &
                        j, ' variable ', i, ' = ', solutions(i,j), ' is outside the sampling box [', xl_log(i), &
                        ', ', xu_log(i), ']'
                    fails = fails + 1
                END IF
            END DO
        END DO
        ! variable 2, [0, 1e-7]: uniform in [log eps, log 1e-7], 42% below log(1e-12)
        frac = REAL(COUNT(solutions(2,:) .LT. LOG(1.0d-12)), C_DOUBLE) / ncol
        IF (ABS(frac - 0.4222d0) .GT. 0.05d0) THEN
            PRINT '(A,F6.3)', 'FAIL: log variant, [0, 1e-7] not uniform in its log box; below log 1e-12: ', frac
            fails = fails + 1
        END IF
        ! variable 1, [-5, 3] shifted by 6: y in [0, log 9], never the natural [-5, 3]'s negative half
        IF (MINVAL(solutions(1,:)) .LT. -1.0d-12) THEN
            PRINT '(A,ES24.16)', 'FAIL: log variant, the shifted variable has a natural (negative) value ', &
                MINVAL(solutions(1,:))
            fails = fails + 1
        END IF
    END SUBROUTINE generator_case_log
END MODULE tgen
