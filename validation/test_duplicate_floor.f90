! eSS's duplicate test next to a coordinate's 0.
!
! check_duplicated_replace (scattersearchfunctions.f90) replaces a reference
! set member that duplicates another: a pair is a duplicate when every
! coordinate passes |a - b| / max(|a|, |b|) < 1e-3 (a zero denominator taken
! as 1). Relative, so next to a coordinate's 0 no pair passes it: +1e-9
! against -1e-9 is a ratio of 2, 0 against 1e-12 one of 1, however close the
! two points are on the scale of the box. In the natural variant that is every
! variable whose box holds 0 (B6, VEP, PLANG); in the log variant every one
! whose box holds x = 1, where the method's coordinate ln x is 0
! (negative-variable review, 2026-10-23, e3). The denominator is now floored
! at 1e-3 of the width of the method's box for a coordinate whose box holds 0
! (XL <= 0 <= XU) and is at most 1e10 wide. A box away from 0 keeps the old
! test, bit for bit: there |a|, |b| >= min(|XL|, |XU|) > 0 and the relative
! test never degenerates.
!
! The pair test is cut VERBATIM out of check_duplicated_replace by
! run_all_tests.sh (block 1zv) -- from ALLOCATE(denom22 to CALL
! reajust_index(BBB) -- and run here with the names it uses, on the real
! common_functions.f90 (max_matrix, replace_matrix, compare_matrix, row_one,
! index_of_ones, reajust_index). Each case is one pair in a 2-variable box:
!
!   1. [-2, 2]: +1e-9 against -1e-9 is a duplicate;
!   2. [-2, 2]: 0 against 1e-12 is a duplicate;
!   3. [-6.9, 6.9] (the log variant's ln x for x in [1e-3, 1e3]): ln x of
!      x = 1 + 2e-7 against x = 1 - 1e-7 is a duplicate;
!   4. [-2, 2]: 0.01 against -0.01 is NOT (the floor, 4e-3, does not merge
!      points that differ on the scale of the box);
!   5. [10, 30] (XL > 0): 17 against 17.01 is a duplicate and 17 against 17.02
!      is not, and the denominator is max(|a|, |b|) bit for bit -- the old test
!      (in every case), as it is for a coordinate of [-2, 2] at 1, above the
!      floor;
!   6. [-1e24, 2] (a PLANG sentinel, width > 1e10): the denominator is
!      max(|a|, |b|) bit for bit, and +1e-9 against -1e-9 is not a duplicate
!      (left as it was);
!   7. [-2, -1e-3] (a box below 0, XU < 0): -1e-3 against -1.0015e-3 (a
!      relative difference of 1.5e-3) is NOT a duplicate and the denominator is
!      max(|a|, |b|) bit for bit -- a floor there (1e-3 W = 2e-3) would merge
!      the pair, a box away from 0 keeps the old test;
!   8. [1e-5, 1e3] (XL > 0, six decades wide): 1e-4 against 1.05e-4 is NOT a
!      duplicate and the denominator is max(|a|, |b|) bit for bit -- a floor
!      there (1e-3 W = 1) would merge the box's lower decades.
!
!   gfortran -std=legacy -cpp -o t scattersearchtypes.f90 common_functions.f90 \
!            test_duplicate_floor.f90 test_misqp_stubs.o
PROGRAM test_duplicate_floor
    USE scattersearchtypes
    USE common_functions
    IMPLICIT NONE
    INTEGER, PARAMETER :: DP = SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)
    INTEGER :: failures
    REAL(KIND=DP) :: ylo, yhi

    failures = 0

    CALL one_pair((/ -2.0_DP, 10.0_DP /), (/ 2.0_DP, 30.0_DP /), (/ 1.0d-9, 17.0_DP /), &
                  (/ -1.0d-9, 17.0_DP /), .TRUE., .FALSE., '[-2, 2]: +1e-9 against -1e-9')
    CALL one_pair((/ -2.0_DP, 10.0_DP /), (/ 2.0_DP, 30.0_DP /), (/ 0.0_DP, 17.0_DP /), &
                  (/ 1.0d-12, 17.0_DP /), .TRUE., .FALSE., '[-2, 2]: 0 against 1e-12')
    ylo = LOG(1.0d-3)
    yhi = LOG(1.0d3)
    CALL one_pair((/ ylo, 10.0_DP /), (/ yhi, 30.0_DP /), (/ LOG(1.0_DP + 2.0d-7), 17.0_DP /), &
                  (/ LOG(1.0_DP - 1.0d-7), 17.0_DP /), .TRUE., .FALSE., &
                  'log variant, [ln 1e-3, ln 1e3]: ln(1 + 2e-7) against ln(1 - 1e-7)')
    CALL one_pair((/ -2.0_DP, 10.0_DP /), (/ 2.0_DP, 30.0_DP /), (/ 0.01_DP, 17.0_DP /), &
                  (/ -0.01_DP, 17.0_DP /), .FALSE., .FALSE., '[-2, 2]: 0.01 against -0.01')
    CALL one_pair((/ -2.0_DP, 10.0_DP /), (/ 2.0_DP, 30.0_DP /), (/ 1.0_DP, 17.0_DP /), &
                  (/ 1.0_DP, 17.01_DP /), .TRUE., .TRUE., '[10, 30] (XL > 0): 17 against 17.01')
    CALL one_pair((/ -2.0_DP, 10.0_DP /), (/ 2.0_DP, 30.0_DP /), (/ 1.0_DP, 17.0_DP /), &
                  (/ 1.0_DP, 17.02_DP /), .FALSE., .TRUE., '[10, 30] (XL > 0): 17 against 17.02')
    CALL one_pair((/ -1.0d24, 10.0_DP /), (/ 2.0_DP, 30.0_DP /), (/ 1.0d-9, 17.0_DP /), &
                  (/ -1.0d-9, 17.0_DP /), .FALSE., .TRUE., '[-1e24, 2] (a sentinel, no scale): +1e-9 against -1e-9')
    CALL one_pair((/ -2.0_DP, 10.0_DP /), (/ -1.0d-3, 30.0_DP /), (/ -1.0d-3, 17.0_DP /), &
                  (/ -1.0015d-3, 17.0_DP /), .FALSE., .TRUE., '[-2, -1e-3] (below 0): -1e-3 against -1.0015e-3')
    CALL one_pair((/ 1.0d-5, 10.0_DP /), (/ 1.0d3, 30.0_DP /), (/ 1.0d-4, 17.0_DP /), &
                  (/ 1.05d-4, 17.0_DP /), .FALSE., .TRUE., '[1e-5, 1e3] (XL > 0, wide): 1e-4 against 1.05e-4')

    WRITE (*,*)
    IF (failures == 0) THEN
        WRITE (*,'(A)') 'PASSED (0 failures)'
    ELSE
        WRITE (*,'(A,I0,A)') 'FAILED (', failures, ' failures)'
        CALL EXIT(1)
    END IF

CONTAINS

    ! One pair (a, b) in the method's box [xl, xu]. want_dup: the verdict.
    ! old_denom: the denominator of coordinate 1 must be max(|a1|, |b1|) bit for
    ! bit (coordinate 2, in [10, 30], always must).
    SUBROUTINE one_pair(xl, xu, a, b, want_dup, old_denom, what)
        REAL(KIND=DP), DIMENSION(2), INTENT(IN) :: xl, xu, a, b
        LOGICAL, INTENT(IN) :: want_dup, old_denom
        CHARACTER(LEN=*), INTENT(IN) :: what
        TYPE(problem) :: problem1
        REAL(KIND=DP), DIMENSION(:,:), ALLOCATABLE :: parents_index1, parents_index2, denom22
        INTEGER, DIMENSION(:), ALLOCATABLE :: index1, BBB
        LOGICAL :: dup

        ALLOCATE(problem1%XL(2), problem1%XU(2))
        problem1%XL = xl
        problem1%XU = xu
        ALLOCATE(parents_index1(2, 1), parents_index2(2, 1), index1(1))
        parents_index1(:, 1) = a
        parents_index2(:, 1) = b
        index1 = 1
        CALL pair_test(problem1, parents_index1, parents_index2, index1, denom22, BBB)
        dup = ALLOCATED(BBB)
        IF (want_dup) THEN
            CALL check(dup, what // ': a duplicate')
        ELSE
            CALL check(.NOT. dup, what // ': not a duplicate')
        END IF
        CALL check(denom22(2, 1) == MAX(ABS(a(2)), ABS(b(2))), &
                   what // ': the XL > 0 coordinate keeps max(|a|, |b|), bit for bit')
        IF (old_denom) CALL check(denom22(1, 1) == MAX(ABS(a(1)), ABS(b(1))), &
                   what // ': coordinate 1 keeps max(|a|, |b|), bit for bit')
        DEALLOCATE(problem1%XL, problem1%XU, parents_index1, parents_index2, index1, denom22)
        IF (ALLOCATED(BBB)) DEALLOCATE(BBB)
    END SUBROUTINE one_pair

    ! The names the shipped fragment uses, declared as check_duplicated_replace
    ! declares them; DIMEN(1) is the number of variables, as shape(refset%x)
    ! gives it there.
    SUBROUTINE pair_test(problem1, parents_index1, parents_index2, index1, denom22, BBB)
        TYPE(problem), INTENT(IN) :: problem1
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:,:), ALLOCATABLE, INTENT(INOUT) :: &
                                                                          parents_index1, parents_index2, denom22
        INTEGER, DIMENSION(:), ALLOCATABLE, INTENT(IN) :: index1
        INTEGER, DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: BBB
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:,:), ALLOCATABLE :: AAA, temp2
        INTEGER, DIMENSION(:), ALLOCATABLE :: index_result
        INTEGER, DIMENSION(:,:), ALLOCATABLE :: index_result2
        CHARACTER(len = 2) :: typesearch
        INTEGER :: auxsize, DIMEN(2)
        INTEGER :: ivar
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: box_width

        DIMEN = shape(parents_index1)
#include "duplicate_pair_test.inc"
        IF (ALLOCATED(index_result2)) DEALLOCATE(index_result2)
        IF (ALLOCATED(index_result)) DEALLOCATE(index_result)
        IF (ALLOCATED(AAA)) DEALLOCATE(AAA)
    END SUBROUTINE pair_test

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

END PROGRAM test_duplicate_floor
