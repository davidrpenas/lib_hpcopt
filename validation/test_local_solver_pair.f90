! validation/test_local_solver_pair.f90 -- layer 1c.
! local_solver_pair (common_functions.f90) splits the C string the input
! parser stored in <local_solvers> ("a,b", NUL-terminated, blanks after the
! NUL) into the two arm names of a roulette, blank-padded for Fortran use.
PROGRAM test_local_solver_pair
  USE iso_c_binding
  USE common_functions
  IMPLICIT NONE
  INTEGER :: fails = 0, n
  CHARACTER(LEN=64, KIND=C_CHAR) :: list
  CHARACTER(LEN=20, KIND=C_CHAR) :: a, b

  list = 'dhc,nl2sol.dn2fb' // C_NULL_CHAR
  n = local_solver_pair(list, a, b)
  IF (n .NE. 2) CALL bad('two names: count')
  IF (TRIM(a) .NE. 'dhc') CALL bad('two names: first')
  IF (TRIM(b) .NE. 'nl2sol.dn2fb') CALL bad('two names: second')
  IF (INDEX(a, C_NULL_CHAR) .NE. 0 .OR. INDEX(b, C_NULL_CHAR) .NE. 0) CALL bad('names carry no NUL')

  list = C_NULL_CHAR                       ! absent field: a NUL in byte 1
  n = local_solver_pair(list, a, b)
  IF (n .NE. 0) CALL bad('absent: count')

  list = 'dhc' // C_NULL_CHAR              ! cannot come from the parser, but the split must not lie
  n = local_solver_pair(list, a, b)
  IF (n .NE. 1) CALL bad('one name: count')
  IF (TRIM(a) .NE. 'dhc') CALL bad('one name: first')

  list = 'nlopt.SBPLX,dhc' // C_NULL_CHAR
  n = local_solver_pair(list, a, b)
  IF (n .NE. 2 .OR. TRIM(a) .NE. 'nlopt.SBPLX' .OR. TRIM(b) .NE. 'dhc') CALL bad('order kept')

  IF (fails .EQ. 0) THEN
     PRINT '(A)', 'test_local_solver_pair: ALL GREEN'
  ELSE
     PRINT '(A,I0,A)', 'test_local_solver_pair: ', fails, ' FAILURE(S)'
     STOP 1
  END IF
CONTAINS
  SUBROUTINE bad(what)
    CHARACTER(LEN=*), INTENT(IN) :: what
    fails = fails + 1
    PRINT '(A,A)', 'FAIL: ', what
  END SUBROUTINE bad
END PROGRAM test_local_solver_pair
