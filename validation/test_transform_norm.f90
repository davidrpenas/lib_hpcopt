! validation/test_transform_norm.f90 -- block 1na.
!
! THE NORMALISATION OF THE STAGE-2 DISTANCE FILTER. ssm_local_filters
! (localsolver.f90) ranks the candidate start points of a local search by their
! distance to the points earlier searches started from and ended at, every
! coordinate divided by its range first (transform_norm). transform_norm sent a
! coordinate EQUAL to its lower bound to 0 and every other one to x / (ub - lb):
! with lb = 0 the two rules agree, with any other lb a point on the bound moved
! by lb / (ub - lb), and its distance to a neighbour was no longer their
! difference over the range. Points sit on their lower bound whenever a
! combination or a mutation is clamped there; in the log variant every box has
! a nonzero lower bound (log lb, or log(lb + shift)), and so do most natural
! ones (AMIGO's lb > 0, BBOB's -5). Review of feat/log-search, item 1.
!
! The subroutine is extracted VERBATIM by the suite block (transform_norm.inc)
! and driven here: two points, one on the lower bound and one d away from it,
! on a box with lb > 0, one with lb = 0 and a log box with lb < 0; their
! normalised distance must be d / (ub - lb). lb = 0 and the degenerate boxes
! (lb == ub, and lb == ub == 0) give what they always gave.
MODULE tn_host
    USE scattersearchtypes
    IMPLICIT NONE
CONTAINS
#include "transform_norm.inc"
END MODULE tn_host

PROGRAM test_transform_norm
    USE scattersearchtypes
    USE tn_host
    IMPLICIT NONE
    INTEGER, PARAMETER :: DP = SELECTED_REAL_KIND(P=PRECISION_D, R=RANGE_D)
    INTEGER, PARAMETER :: NV = 5
    REAL(KIND=DP), DIMENSION(:,:), ALLOCATABLE :: old, new
    REAL(KIND=DP), DIMENSION(:), ALLOCATABLE :: lb, ub
    REAL(KIND=DP) :: d(NV), got, want
    INTEGER :: i, failures

    failures = 0
    ALLOCATE(lb(NV), ub(NV), old(NV, 2), new(NV, 2))
    ! lb > 0 (AMIGO-like), lb = 0, a log box (log 0.01 .. log 0.88), lb == ub, lb == ub == 0
    lb = (/ 10.0_DP, 0.0_DP, -4.6051701859880914_DP, 3.0_DP, 0.0_DP /)
    ub = (/ 1000.0_DP, 5.0_DP, -0.12783337150988489_DP, 3.0_DP, 0.0_DP /)
    d  = (/ 7.5_DP, 1.25_DP, 0.5_DP, 0.0_DP, 0.0_DP /)
    old(:, 1) = lb                 ! a point on its lower bound
    old(:, 2) = lb + d             ! and one d away from it
    CALL transform_norm(old, new, ub, lb)

    DO i = 1, 3
        got  = new(i, 2) - new(i, 1)
        want = d(i) / (ub(i) - lb(i))
        IF (ABS(got - want) > 1.0E-15_DP * MAX(1.0_DP, ABS(want))) THEN
            PRINT '(A,I0,A,ES24.16,A,ES24.16)', 'FAIL: coordinate ', i, &
                ': the normalised distance from the lower bound is ', got, ', expected ', want
            failures = failures + 1
        END IF
    END DO
    IF (new(2, 1) /= 0.0_DP .OR. new(2, 2) /= old(2, 2) / (ub(2) - lb(2))) THEN
        PRINT '(A)', 'FAIL: lb = 0: x / (ub - lb), bit for bit, as before'
        failures = failures + 1
    END IF
    IF (ANY(new(4:5, :) /= 0.0_DP)) THEN
        PRINT '(A)', 'FAIL: a degenerate box (lb == ub, or lb == ub == 0) normalises to 0, as before'
        failures = failures + 1
    END IF

    IF (failures == 0) THEN
        PRINT '(A)', 'ok  : transform_norm: a point on a nonzero lower bound keeps its distance to the others ' // &
                     '(lb > 0 and a log box with lb < 0); lb = 0 and the degenerate boxes as before'
    ELSE
        PRINT '(A,I0,A)', 'FAIL: test_transform_norm: ', failures, ' failure(s)'
        STOP 1
    END IF
END PROGRAM test_transform_norm
