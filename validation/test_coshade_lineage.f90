! validation/test_coshade_lineage.f90 -- layer 1c.
! The reception rule of COSHADE on a 6-row
! population: replace the ancestor when the candidate beats it, else the
! worst row (which inherits the id), else discard; the loser is returned for
! the archive; nothing else in the population moves.
! coshade_lineage_receive is compiled FROM THE REAL SOURCE (awk extraction
! into coshade_pure.inc, like generate_settings_coshade).
MODULE coshade_pure_under_test
    USE iso_c_binding
    USE scattersearchtypes
    IMPLICIT NONE
    INCLUDE 'coshade_pure_consts.inc'
CONTAINS
    INCLUDE 'coshade_pure.inc'
END MODULE coshade_pure_under_test

PROGRAM test_coshade_lineage
  USE iso_c_binding
  USE scattersearchtypes
  USE coshade_pure_under_test
  IMPLICIT NONE
  INTEGER :: fails = 0
  TYPE(Refsettype) :: r
  INTEGER :: lineage(6), replaced, branch, i
  REAL(C_DOUBLE) :: cx(2), cnlc(1), cnlc2(2), rx(2)
  INTEGER, PARAMETER :: nvar = 2, nconst = 0

  CALL fresh()
  ! 1. id 4 exists (row 3, fpen 30) and the candidate is better: row 3 replaced, id kept
  cx = (/ 4.0d0, 4.0d0 /)
  CALL coshade_lineage_receive(r, lineage, nconst, cx, 25.0d0, 0.0d0, 25.0d0, cnlc, 4, rx, replaced, branch)
  IF (branch .NE. 1 .OR. replaced .NE. 1) CALL bad('lineage hit: branch 1')
  IF (r%fpen(3) .NE. 25.0d0 .OR. ANY(r%x(:,3) .NE. cx) .OR. lineage(3) .NE. 4) CALL bad('lineage hit: row 3 replaced, id kept')
  IF (ANY(rx .NE. (/ 3.0d0, 3.0d0 /))) CALL bad('lineage hit: the loser is returned')
  IF (r%fpen(1) .NE. 10.0d0 .OR. r%fpen(6) .NE. 60.0d0) CALL bad('lineage hit: other rows untouched')

  CALL fresh()
  ! 2. id 4 exists but the occupant is better (30 < 35): worst row (6, fpen 60) replaced, inherits id 4
  CALL coshade_lineage_receive(r, lineage, nconst, cx, 35.0d0, 0.0d0, 35.0d0, cnlc, 4, rx, replaced, branch)
  IF (branch .NE. 2 .OR. replaced .NE. 1) CALL bad('occupant better: branch 2')
  IF (r%fpen(6) .NE. 35.0d0 .OR. lineage(6) .NE. 4 .OR. r%fpen(3) .NE. 30.0d0) &
      CALL bad('occupant better: worst replaced, id inherited')
  IF (ANY(rx .NE. (/ 6.0d0, 6.0d0 /))) CALL bad('occupant better: the worst is returned')

  CALL fresh()
  ! 3. id 99 unknown (LPSR removed it), candidate beats the worst: branch 2
  CALL coshade_lineage_receive(r, lineage, nconst, cx, 55.0d0, 0.0d0, 55.0d0, cnlc, 99, rx, replaced, branch)
  IF (branch .NE. 2 .OR. lineage(6) .NE. 99 .OR. r%fpen(6) .NE. 55.0d0) CALL bad('unknown id: worst replaced')

  CALL fresh()
  ! 4. worse than everything: discarded, nothing moves
  CALL coshade_lineage_receive(r, lineage, nconst, cx, 61.0d0, 0.0d0, 61.0d0, cnlc, 99, rx, replaced, branch)
  IF (branch .NE. 3 .OR. replaced .NE. 0) CALL bad('discard: branch 3')
  IF (ANY(r%fpen .NE. (/ 10.0d0, 20.0d0, 30.0d0, 40.0d0, 50.0d0, 60.0d0 /))) CALL bad('discard: population untouched')

  CALL fresh()
  ! 5. equal to the occupant is NOT better: falls to the worst-row test; equal to the worst is not better either
  CALL coshade_lineage_receive(r, lineage, nconst, cx, 60.0d0, 0.0d0, 60.0d0, cnlc, 6, rx, replaced, branch)
  IF (branch .NE. 3) CALL bad('ties never replace')

  ! 6. nconst = 2: the constraint values travel with the point. The routine
  ! reads refset%nlc only when nconst > 0, so a run WITH constraints is the
  ! only one that exercises this line at all -- every case above has nconst 0
  ! and an unallocated refset%nlc.
  CALL fresh()
  IF (ALLOCATED(r%nlc)) DEALLOCATE(r%nlc)
  ALLOCATE(r%nlc(2, 6))
  DO i = 1, 6
     r%nlc(:, i) = REAL(i, C_DOUBLE)          ! every column holds its row number
  END DO
  cnlc2 = (/ 7.0d0, 8.0d0 /)
  ! the case-1 lineage hit: id 4 is row 3, fpen 30, and 25 beats it
  CALL coshade_lineage_receive(r, lineage, 2, cx, 25.0d0, 0.0d0, 25.0d0, cnlc2, 4, rx, replaced, branch)
  IF (branch .NE. 1 .OR. replaced .NE. 1) CALL bad('nconst 2: lineage hit is still branch 1')
  IF (ANY(r%nlc(:, 3) .NE. cnlc2)) CALL bad('nconst 2: the replaced row takes the candidate nlc')
  IF (ANY(r%nlc(:, 1) .NE. 1.0d0) .OR. ANY(r%nlc(:, 2) .NE. 2.0d0) .OR. &
      ANY(r%nlc(:, 4) .NE. 4.0d0) .OR. ANY(r%nlc(:, 5) .NE. 5.0d0) .OR. &
      ANY(r%nlc(:, 6) .NE. 6.0d0)) CALL bad('nconst 2: every other nlc column untouched')

  IF (fails .GT. 0) THEN
     PRINT *, 'test_coshade_lineage: FAILED', fails
     STOP 1
  END IF
  PRINT *, 'test_coshade_lineage: PASSED (0 failures)'
CONTAINS
  SUBROUTINE fresh()
    INTEGER :: i
    IF (ALLOCATED(r%x)) DEALLOCATE(r%x, r%f, r%fpen, r%penalty)
    ALLOCATE(r%x(nvar, 6), r%f(6), r%fpen(6), r%penalty(6))
    DO i = 1, 6
       r%x(:, i) = REAL(i, C_DOUBLE); r%f(i) = 10.0d0 * i; r%fpen(i) = 10.0d0 * i; r%penalty(i) = 0.0d0
    END DO
    lineage = (/ 2, 1, 4, 3, 6, 5 /)          ! ids are not row numbers
  END SUBROUTINE fresh
  SUBROUTINE bad(what)
    CHARACTER(LEN=*), INTENT(IN) :: what
    PRINT *, 'test_coshade_lineage: ', what
    fails = fails + 1
  END SUBROUTINE bad
END PROGRAM test_coshade_lineage
