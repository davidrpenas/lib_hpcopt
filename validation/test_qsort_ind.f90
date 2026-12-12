! QsortC_ind took its two-element branch for every size not greater than 2, so a
! one-element array read A(2) and, when the comparison went the other way, wrote
! A(2) and ind(2) as well -- past the end of both. Callers size these arrays with
! size(childset%fpen), which is 1 whenever a single child survives the filters.
!
! Compile with -fcheck=bounds so the defect aborts instead of quietly corrupting
! whatever follows the array:
!
!   gfortran -fcheck=bounds -o t scattersearchtypes.f90 qsort_mod.f90 \
!            test_qsort_ind.f90 && ./t
!
! The size-2 cases are here to show the fix did not change the branch that was
! doing its job.
PROGRAM test_qsort_ind
    USE qsort_module
    IMPLICIT NONE
    INTEGER, PARAMETER :: DP = SELECTED_REAL_KIND(P=PRECISION_D, R=RANGE_D)
    REAL(KIND=DP) :: a1(1), a2(2)
    INTEGER :: i1(1), i2(2)
    INTEGER :: failures

    failures = 0

    ! one element: already sorted, and the only honest permutation is [1]
    a1 = (/ 3.5_DP /)
    i1 = -1
    CALL QsortC_ind(a1, i1)
    CALL check(i1(1) == 1, 'size 1 gives ind = [1]')
    CALL check(a1(1) == 3.5_DP, 'size 1 leaves the value alone')

    ! two elements, already ordered
    a2 = (/ 1.0_DP, 2.0_DP /)
    i2 = -1
    CALL QsortC_ind(a2, i2)
    CALL check(i2(1) == 1 .AND. i2(2) == 2, 'size 2 in order keeps [1,2]')
    CALL check(a2(1) == 1.0_DP .AND. a2(2) == 2.0_DP, 'size 2 in order unchanged')

    ! two elements, reversed: the branch that also does the swap
    a2 = (/ 2.0_DP, 1.0_DP /)
    i2 = -1
    CALL QsortC_ind(a2, i2)
    CALL check(i2(1) == 2 .AND. i2(2) == 1, 'size 2 reversed gives [2,1]')
    CALL check(a2(1) == 1.0_DP .AND. a2(2) == 2.0_DP, 'size 2 reversed is sorted')

    WRITE (*,*)
    IF (failures == 0) THEN
        WRITE (*,'(A)') 'PASSED (0 failures)'
    ELSE
        WRITE (*,'(A,I0,A)') 'FAILED (', failures, ' failures)'
        CALL EXIT(1)
    END IF

CONTAINS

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

END PROGRAM test_qsort_ind
