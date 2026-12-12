! Layer 1c: the donor draw shade and coshade now share,
! common_functions::draw_donors, against the MATLAB rule of
! eLSHADEplus.m:579-607:
!
!     point1 /= i;   point2 not in {i, point1};   pbest is NOT excluded.
!
! coshade.f90 used to drop pbest_selected from both draws (and i from the pbest
! draw), which shrinks the choice set and biases it the harder LPSR shrinks the
! population. So the assertion that matters here is REACHABILITY: over many
! draws every legal index, pbest included, must come up as point1 and as
! point2. A run of the pre-fix rule leaves the pbest slot empty and fails.
!
! The second half covers the degenerate populations the reachability sweeps
! cannot reach: with fewer than two individuals (or fewer than three slots
! across population and archive) no legal draw exists and the rejection loops
! would never exit. draw_donors returns point1 = point2 = i there, and these
! cases would HANG rather than fail without the guard.
PROGRAM test_coshade_donors
  USE common_functions
  USE iso_c_binding
  IMPLICIT NONE
  INTEGER :: fails

  fails = 0

  ! A comfortable refset with an archive behind it.
  CALL sweep(6, 3, 2, 3, fails)
  ! The LPSR floor: four individuals, no archive. This is where excluding pbest
  ! hurt most -- one index in four struck off the choice set.
  CALL sweep(4, 0, 1, 2, fails)
  ! pbest at the end of the refset, i at the front.
  CALL sweep(5, 4, 1, 5, fails)

  ! The degenerate populations, where no legal draw exists at all and the
  ! rejection loops used to spin forever. The contract is point1 = point2 = i,
  ! which the callers read as "skip this individual".
  CALL degenerate(1, 0, 1, fails)   ! one individual: no point1 /= i
  CALL degenerate(2, 0, 2, fails)   ! two, no archive: no point2 outside {i,p1}
  CALL degenerate(1, 3, 1, fails)   ! one individual, archive behind it: still no point1

  ! And the smallest case that is NOT degenerate still draws legally: three
  ! individuals, no archive -- one candidate for point1 and one left for point2.
  ! (dim_refset = 2 with one archive entry is legal too, by the same count: the
  ! single archive slot is the only candidate left for point2. It is not swept
  ! here because reachability cannot hold there -- point1 takes the only other
  ! individual every time, so it can never come up as point2.)
  CALL sweep(3, 0, 1, 3, fails)

  IF (fails .GT. 0) THEN
     PRINT *, 'test_coshade_donors: FAILED', fails
     STOP 1
  END IF
  PRINT *, 'test_coshade_donors: PASSED (0 failures)'

CONTAINS

  SUBROUTINE sweep(dim_refset, arch, i, pbest, fails)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: dim_refset, arch, i, pbest
    INTEGER, INTENT(INOUT) :: fails
    INTEGER, PARAMETER :: NDRAW = 4000
    TYPE(C_PTR) :: exp1
    INTEGER :: k, p1, p2, ntot, bad, miss1, miss2
    INTEGER :: seen1(dim_refset), seen2(dim_refset + arch)

    exp1 = C_NULL_PTR
    ntot = dim_refset + arch
    bad = 0
    seen1 = 0
    seen2 = 0

    DO k = 1, NDRAW
       CALL draw_donors(exp1, i, dim_refset, arch, p1, p2)

       ! In range, and the two exclusions the reference does impose.
       IF (p1 .LT. 1) bad = bad + 1
       IF (p1 .GT. dim_refset) bad = bad + 1
       IF (p2 .LT. 1) bad = bad + 1
       IF (p2 .GT. ntot) bad = bad + 1
       IF (p1 .EQ. i) bad = bad + 1
       IF (p2 .EQ. i) bad = bad + 1
       IF (p2 .EQ. p1) bad = bad + 1

       IF (p1 .GE. 1) THEN
          IF (p1 .LE. dim_refset) seen1(p1) = seen1(p1) + 1
       END IF
       IF (p2 .GE. 1) THEN
          IF (p2 .LE. ntot) seen2(p2) = seen2(p2) + 1
       END IF
    END DO

    ! Reachability: every index but i must show up in both draws.
    miss1 = 0
    DO k = 1, dim_refset
       IF (k .NE. i) THEN
          IF (seen1(k) .EQ. 0) miss1 = miss1 + 1
       END IF
    END DO
    miss2 = 0
    DO k = 1, ntot
       IF (k .NE. i) THEN
          IF (seen2(k) .EQ. 0) miss2 = miss2 + 1
       END IF
    END DO

    PRINT '(A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A,I0)', &
       ' sweep dim_refset=', dim_refset, ' archive=', arch, ' i=', i, &
       ' pbest=', pbest, ': violations=', bad, ' unreachable(p1)=', miss1, &
       ' unreachable(p2)=', miss2, ' pbest drawn as p1/p2 = ', &
       seen1(pbest) + seen2(pbest)

    IF (bad .GT. 0) fails = fails + 1
    IF (miss1 .GT. 0) fails = fails + 1
    IF (miss2 .GT. 0) fails = fails + 1

    ! Spelled out separately from the coverage loops above: pbest is exactly
    ! the index coshade used to exclude, so name it in the failure.
    IF (pbest .NE. i) THEN
       IF (seen1(pbest) .EQ. 0) THEN
          PRINT *, '   pbest NEVER drawn as point1 -- the pre-fix exclusion'
          fails = fails + 1
       END IF
       IF (seen2(pbest) .EQ. 0) THEN
          PRINT *, '   pbest NEVER drawn as point2 -- the pre-fix exclusion'
          fails = fails + 1
       END IF
    END IF

  END SUBROUTINE sweep

  ! A population too small to draw from. The routine must RETURN -- the test
  ! hanging is the failure mode this guards against -- and must return the
  ! agreed sentinel rather than an out-of-range index.
  SUBROUTINE degenerate(dim_refset, arch, i, fails)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: dim_refset, arch, i
    INTEGER, INTENT(INOUT) :: fails
    TYPE(C_PTR) :: exp1
    INTEGER :: k, p1, p2, bad

    exp1 = C_NULL_PTR
    bad = 0

    DO k = 1, 100
       CALL draw_donors(exp1, i, dim_refset, arch, p1, p2)
       IF (p1 .NE. i) bad = bad + 1
       IF (p2 .NE. i) bad = bad + 1
    END DO

    PRINT '(A,I0,A,I0,A,I0,A,I0)', &
       ' degenerate dim_refset=', dim_refset, ' archive=', arch, ' i=', i, &
       ': returns, sentinel violations=', bad

    IF (bad .GT. 0) fails = fails + 1
  END SUBROUTINE degenerate

END PROGRAM test_coshade_donors
