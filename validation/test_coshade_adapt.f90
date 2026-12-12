! validation/test_coshade_adapt.f90 -- layer 1c.
! The master's decision on an adaptation request, on
! scoreboards of 5 workers. Same extraction as test_coshade_lineage.
MODULE coshade_pure_under_test
    USE iso_c_binding
    USE scattersearchtypes
    IMPLICIT NONE
    INCLUDE 'coshade_pure_consts.inc'
CONTAINS
    INCLUDE 'coshade_pure.inc'
END MODULE coshade_pure_under_test

PROGRAM test_coshade_adapt
  USE iso_c_binding
  USE coshade_pure_under_test
  IMPLICIT NONE
  INTEGER :: fails = 0, action, source
  REAL(C_DOUBLE) :: score(5)
  INTEGER :: cfg(5), adapted(5)
  INTEGER, PARAMETER :: max_adapt = 2      ! floor((6-1)/2)

  ! best is worker 3 (score 9), requester 1 has its own config, cap free -> copy 3
  score = (/ 0.0d0, 4.0d0, 9.0d0, 1.0d0, 2.0d0 /); cfg = (/ 11, 12, 13, 14, 15 /); adapted = 0
  CALL coshade_adapt_decision(1, 5, score, cfg, adapted, 0, max_adapt, action, source)
  CALL expect(action, source, 1, 3, 'copy the best')

  ! the best already runs the requester's configuration -> fresh
  cfg = (/ 13, 12, 13, 14, 15 /)
  CALL coshade_adapt_decision(1, 5, score, cfg, adapted, 0, max_adapt, action, source)
  CALL expect(action, source, 2, 3, 'same config as the best -> fresh')

  ! two OTHER workers (= max_adapt) already run the best's config -> random
  cfg = (/ 11, 13, 13, 13, 15 /)
  CALL coshade_adapt_decision(1, 5, score, cfg, adapted, 0, max_adapt, action, source)
  CALL expect(action, source, 3, 3, 'half on the best -> random')

  ! only ONE other worker on the best's config (the best itself does not count) -> copy
  cfg = (/ 11, 13, 13, 14, 15 /)
  CALL coshade_adapt_decision(1, 5, score, cfg, adapted, 0, max_adapt, action, source)
  CALL expect(action, source, 1, 3, 'the best itself is not counted -> copy')
  ! three ranks (max_adapt = 1): a fresh board must still allow a copy
  CALL coshade_adapt_decision(1, 5, score, (/ 11, 12, 13, 14, 15 /), adapted, 0, 1, action, source)
  CALL expect(action, source, 1, 3, 'max_adapt 1, nobody else on the best -> copy')

  ! cap reached -> refuse
  cfg = (/ 11, 12, 13, 14, 15 /)
  CALL coshade_adapt_decision(1, 5, score, cfg, adapted, 3, max_adapt, action, source)
  CALL expect(action, source, 4, 3, 'cap reached -> refuse')

  ! second request from an adapted worker -> fresh, whatever the board says
  adapted(1) = 1
  CALL coshade_adapt_decision(1, 5, score, cfg, adapted, 3, max_adapt, action, source)
  CALL expect(action, source, 5, 3, 'second request -> fresh')

  ! the requester's own score is zeroed by the caller: with every other score 0 the best is
  ! the lowest index (MAXLOC), and copying it is still a copy
  score = 0.0d0; adapted = 0
  CALL coshade_adapt_decision(4, 5, score, cfg, adapted, 0, max_adapt, action, source)
  CALL expect(action, source, 1, 1, 'all scores zero -> lowest index is the best')

  IF (fails .GT. 0) THEN
     PRINT *, 'test_coshade_adapt: FAILED', fails
     STOP 1
  END IF
  PRINT *, 'test_coshade_adapt: PASSED (0 failures)'
CONTAINS
  SUBROUTINE expect(a, s, wa, ws, name)
    INTEGER, INTENT(IN) :: a, s, wa, ws
    CHARACTER(LEN=*), INTENT(IN) :: name
    IF (a .NE. wa .OR. s .NE. ws) THEN
       PRINT *, 'test_coshade_adapt: ', name, ' gave', a, s, ' expected', wa, ws
       fails = fails + 1
    END IF
  END SUBROUTINE expect
END PROGRAM test_coshade_adapt
