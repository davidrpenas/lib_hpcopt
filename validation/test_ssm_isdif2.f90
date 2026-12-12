! ssm_isdif2 judges every stored local solution by the same relative test.
!
! ssm_local_filters (localsolver.f90) keeps a local search's solution as a new
! local solution only if ssm_isdif2 finds it different from every one already
! stored (f = 0 with flag 1). MATLAB's ssm_isdif2 tests each stored solution g
! the same way, per coordinate:
!
!     num = |x - g|,  denom = min(|x|, |g|),  denom(denom < eps) = 1,
!     the same  iff  num ./ denom < tol everywhere          (tol = 1e-2 there)
!
! The port set typesearch = "LT" ONCE, before the loop over the stored
! solutions, and turned it into "GE" inside the loop for the tolerance test. So
! from the second stored solution on, the eps test read "denom >= eps": every
! ordinary denominator became 1 (the relative test turned ABSOLUTE, |x - g| <
! 1e-2) and the ones under eps kept their near-zero value (0 against 1e-20 was
! "different" by an infinite ratio). Which test a solution got depended on its
! column in the store (negative-variable review, 2026-10-23, e3).
!
! The REAL ssm_isdif2, extracted verbatim from localsolver.f90 by
! run_all_tests.sh (block 1zv), with the real find_in_vector of
! common_functions.f90, is driven with two stored solutions, the one that
! matters in column 1 and in column 2:
!
!   1. a relative 1e-3 match at values ~1e3 (absolute difference 0.5) is the
!      SAME, in either column;
!   2. a relative 50 % difference at values ~1e-4 (absolute 5e-5) is
!      DIFFERENT, in either column;
!   3. 0 against 1e-20 is the SAME (both under eps: denominator 1), in either
!      column;
!   4. f counts the stored solutions judged the same: x stored twice is 2.
!
!   gfortran -fcheck=bounds -std=legacy -cpp -o t scattersearchtypes.f90 \
!            common_functions.f90 test_ssm_isdif2.f90 test_misqp_stubs.o
MODULE isdif2_under_test
    USE scattersearchtypes
    USE common_functions
    IMPLICIT NONE
CONTAINS
#include "ssm_isdif2.inc"
END MODULE isdif2_under_test

PROGRAM test_ssm_isdif2
    USE scattersearchtypes
    USE isdif2_under_test
    IMPLICIT NONE
    INTEGER, PARAMETER :: DP = SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)
    INTEGER, PARAMETER :: NV = 3
    INTEGER :: failures
    REAL(KIND=DP), DIMENSION(NV) :: unrelated, g1, x1, g2, x2, g3, x3

    failures = 0
    ! A stored solution nothing below is close to.
    unrelated = (/ 7.0_DP, -3.0_DP, 0.25_DP /)

    ! 1. relative 1e-3 at ~1e3: the same (absolute difference 0.5 >= 1e-2)
    g1 = (/ 500.0_DP, 1000.0_DP, 2.0_DP /)
    x1 = g1 * (1.0_DP + 1.0d-3)
    CALL both_columns(x1, g1, 1.0_DP, 'a relative 1e-3 match at ~1e3 (|dx| 0.5)')

    ! 2. relative 50 % at ~1e-4: different (absolute difference 5e-5 < 1e-2)
    g2 = (/ 1.0d-4, 2.0d-4, 3.0d-4 /)
    x2 = g2 * 1.5_DP
    CALL both_columns(x2, g2, 0.0_DP, 'a relative 50 % difference at ~1e-4 (|dx| 5e-5)')

    ! 3. 0 against 1e-20: both under eps, the denominator is 1, the same
    g3 = (/ 0.0_DP, 1.5_DP, -2.0_DP /)
    x3 = (/ 1.0d-20, 1.5_DP, -2.0_DP /)
    CALL both_columns(x3, g3, 1.0_DP, '0 against 1e-20 (both under eps)')

    ! 4. the count
    CALL one_case(x1, g1, g1, 2.0_DP, 'x stored twice: f = 2')

    WRITE (*,*)
    IF (failures == 0) THEN
        WRITE (*,'(A)') 'PASSED (0 failures)'
    ELSE
        WRITE (*,'(A,I0,A)') 'FAILED (', failures, ' failures)'
        CALL EXIT(1)
    END IF

CONTAINS

    ! The stored solution g as column 1 next to an unrelated one, and as column 2.
    SUBROUTINE both_columns(x, g, f_want, what)
        REAL(KIND=DP), DIMENSION(NV), INTENT(IN) :: x, g
        REAL(KIND=DP), INTENT(IN) :: f_want
        CHARACTER(LEN=*), INTENT(IN) :: what
        CALL one_case(x, g, unrelated, f_want, TRIM(what) // ', stored as column 1')
        CALL one_case(x, unrelated, g, f_want, TRIM(what) // ', stored as column 2')
    END SUBROUTINE both_columns

    SUBROUTINE one_case(x, c1, c2, f_want, what)
        REAL(KIND=DP), DIMENSION(NV), INTENT(IN) :: x, c1, c2
        REAL(KIND=DP), INTENT(IN) :: f_want
        CHARACTER(LEN=*), INTENT(IN) :: what
        REAL(KIND=DP), DIMENSION(:), ALLOCATABLE :: xa
        REAL(KIND=DP), DIMENSION(:,:), ALLOCATABLE :: group
        INTEGER, DIMENSION(:), ALLOCATABLE :: ind, ind2
        REAL(KIND=DP) :: f
        CHARACTER(LEN=200) :: line

        ALLOCATE(xa(NV), group(NV, 2))
        xa = x
        group(:, 1) = c1
        group(:, 2) = c2
        f = -1.0_DP
        CALL ssm_isdif2(xa, group, 1d-2, 1, f, ind, ind2)
        WRITE (line, '(A,F4.1,A,F4.1,A)') ' (f = ', f, ', want ', f_want, ')'
        CALL check(f == f_want, TRIM(what) // TRIM(line))
        DEALLOCATE(xa, group)
        IF (ALLOCATED(ind)) DEALLOCATE(ind)
        IF (ALLOCATED(ind2)) DEALLOCATE(ind2)
    END SUBROUTINE one_case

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

END PROGRAM test_ssm_isdif2
