! validation/test_coshade_profiles.f90 -- layer 1c.
! The per-worker configuration COSHADE draws (pair from
! the input since 2026-09-30): every draw inside its profile's ranges, the two
! arms always the two positions of <local_solvers>, the 12-double message an
! exact round trip, config ids distinct.
! Links test_donor_stubs.c (a scripted LCG) so the draws are reproducible
! and cover the ranges.
PROGRAM test_coshade_profiles
  USE iso_c_binding
  USE coshade_profiles
  IMPLICIT NONE
  INTEGER :: fails = 0, p, i, counter
  TYPE(C_PTR) :: exp1 = C_NULL_PTR
  TYPE(coshade_settings) :: s, t
  REAL(C_DOUBLE), DIMENSION(COSHADE_SETTINGS_LEN) :: buf
  INTEGER :: accept
  INTEGER, PARAMETER :: nvar = 7
  INTEGER :: seen_rule(5)
  CHARACTER(LEN=20, KIND=C_CHAR) :: nm
  CHARACTER(LEN=20, KIND=C_CHAR), DIMENSION(2) :: arm

  arm(1) = 'dhc'
  arm(2) = 'nl2sol.dn2fb'

  DO p = 1, 3
     seen_rule = 0
     DO i = 1, 10000
        CALL coshade_draw_settings_profile(exp1, p, nvar, s)
        IF (s%profile .NE. p) CALL bad('profile echoed')
        IF (s%balance .LT. COSHADE_BALANCE_LO(p) .OR. s%balance .GT. COSHADE_BALANCE_HI(p)) CALL bad('balance range')
        IF (s%n2 .LT. COSHADE_N2_LO(p) .OR. s%n2 .GT. COSHADE_N2_HI(p)) CALL bad('n2 range')
        IF (s%n1 .NE. s%n2) CALL bad('n1 = n2')
        IF (s%local_max_evals .NE. COSHADE_LS_EVALS_FACTOR(p) * nvar) CALL bad('local_max_evals')
        IF (s%bound_rule .LT. 1 .OR. s%bound_rule .GT. 5) CALL bad('bound rule id')
        seen_rule(s%bound_rule) = seen_rule(s%bound_rule) + 1
        IF (s%solver_a .NE. COSHADE_ARM_FIRST) CALL bad('arm 1 is the first name of <local_solvers>')
        IF (s%solver_b .NE. COSHADE_ARM_SECOND) CALL bad('arm 2 is the second name of <local_solvers>')
        IF (fails .GT. 0) EXIT
     END DO
     IF (ANY(seen_rule .EQ. 0)) CALL bad('every bound rule reachable')
  END DO

  ! Round trip of the 12 doubles, accept carried, config id from the counter.
  counter = 0
  CALL coshade_draw_settings(exp1, nvar, 3, counter, s)
  IF (counter .NE. 1 .OR. s%config_id .NE. 3000001) CALL bad('config id = idp*1e6 + counter')
  CALL coshade_settings_pack(s, 1, buf)
  CALL coshade_settings_unpack(buf, t, accept)
  IF (accept .NE. 1) CALL bad('accept round trip')
  IF (.NOT. coshade_settings_equal(s, t)) CALL bad('equal after round trip')
  IF (t%profile .NE. s%profile .OR. t%n2 .NE. s%n2 .OR. t%n1 .NE. s%n1 .OR. t%local_max_evals .NE. s%local_max_evals &
      .OR. t%bound_rule .NE. s%bound_rule .OR. t%solver_a .NE. s%solver_a .OR. t%solver_b .NE. s%solver_b &
      .OR. t%balance .NE. s%balance) CALL bad('every field round trips exactly')
  CALL coshade_draw_settings(exp1, nvar, 3, counter, t)
  IF (coshade_settings_equal(s, t)) CALL bad('second draw has a new id')

  ! The names are the input's, by position; an unknown position is named so.
  ! gfortran 10.1.0 on this cluster cannot parse a substring of a function-call
  ! result directly in an expression (f()(1:n)); assign to a temp first.
  nm = coshade_solver_name(s%solver_a, arm)
  IF (nm(1:3) .NE. 'dhc') CALL bad('arm 1 name')
  nm = coshade_solver_name(s%solver_b, arm)
  IF (nm(1:12) .NE. 'nl2sol.dn2fb') CALL bad('arm 2 name')
  nm = coshade_solver_name(99, arm)
  IF (nm(1:7) .NE. 'unknown') CALL bad('unknown position -> unknown')

  IF (fails .GT. 0) THEN
     PRINT *, 'test_coshade_profiles: FAILED', fails
     STOP 1
  END IF
  PRINT *, 'test_coshade_profiles: PASSED (0 failures)'
CONTAINS
  SUBROUTINE bad(what)
    CHARACTER(LEN=*), INTENT(IN) :: what
    PRINT *, 'test_coshade_profiles: ', what
    fails = fails + 1
  END SUBROUTINE bad
END PROGRAM test_coshade_profiles
