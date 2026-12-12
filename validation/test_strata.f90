! The first five members of the initial population are drawn one per stratum:
! random_Vector_5 computes (u + cont)/5 with u in [0,1), so cont = 0..4 tiles
! [0,1) in five equal pieces and the five points cover the box once.
!
! The caller passed the loop index, and the loop runs 1..5 -- because that index
! is also the column of `solutions` and has to. So the strata came out
! [0.2,0.4) ... [1.0,1.2): the bottom fifth of the box was never sampled, and
! the fifth point always landed at or above the upper bound, outside the box the
! problem declared.
!
! Reproduced here on the arithmetic itself, over the whole range of u, rather
! than on a run: the defect is in which interval each stratum covers, and that
! is not a thing a sample of draws demonstrates.
!
!   gfortran -std=legacy -o t test_strata.f90 && ./t
PROGRAM test_strata
    IMPLICIT NONE
    INTEGER, PARAMETER :: DP = KIND(1.0d0)
    REAL(KIND=DP), PARAMETER :: XL = -3.0_DP, XU = 7.0_DP
    INTEGER :: failures, k
    REAL(KIND=DP) :: lo_old, hi_old, lo_new, hi_new, cover_lo, cover_hi

    failures = 0

    ! Each stratum maps u in [0,1) to the half-open interval below. u is never
    ! 1, so the top of each interval is a supremum, which is what makes the
    ! five of them tile the box exactly when cont starts at 0.
    WRITE (*,'(A)') 'stratum   passing i (old)        passing i-1 (new)'
    cover_lo =  huge(1.0_DP)
    cover_hi = -huge(1.0_DP)
    DO k = 1, 5
        lo_old = pt(0.0_DP, k)
        hi_old = pt(1.0_DP, k)
        lo_new = pt(0.0_DP, k - 1)
        hi_new = pt(1.0_DP, k - 1)
        WRITE (*,'(I4,4X,2F10.4,4X,2F10.4)') k, lo_old, hi_old, lo_new, hi_new
        IF (lo_new < cover_lo) cover_lo = lo_new
        IF (hi_new > cover_hi) cover_hi = hi_new
        ! the old numbering put the last stratum entirely outside the box
        IF (k == 5) THEN
            CALL check(lo_old >= XU, 'the fifth point used to start at the upper bound')
            CALL check(hi_new <= XU, 'and now stays inside it')
        END IF
    END DO

    CALL check(pt(0.0_DP, 0) == XL, 'the first stratum now starts at the lower bound')
    CALL check(cover_lo == XL, 'the five strata reach the bottom of the box')
    CALL check(cover_hi == XU, 'and the top of it')
    CALL check(pt(0.0_DP, 1) > XL, 'the old numbering left the bottom fifth unsampled')

    WRITE (*,*)
    IF (failures == 0) THEN
        WRITE (*,'(A)') 'PASSED (0 failures)'
    ELSE
        WRITE (*,'(A,I0,A)') 'FAILED (', failures, ' failures)'
        CALL EXIT(1)
    END IF

CONTAINS

    ! random_Vector_5, for one coordinate, with the draw handed in
    REAL(KIND=DP) FUNCTION pt(u, cont)
        REAL(KIND=DP), INTENT(IN) :: u
        INTEGER, INTENT(IN) :: cont
        REAL(KIND=DP) :: r
        r = (u + REAL(cont, DP)) / 5.0_DP
        pt = (XU - XL) * r + XL
    END FUNCTION pt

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

END PROGRAM test_strata
