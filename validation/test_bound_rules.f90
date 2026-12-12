! validation/test_bound_rules.f90 -- layer 1c.
! The five bound corrections a COSHADE worker may draw,
! one routine in common_functions so the kernel copy in coshade.f90 and this
! test talk about the same code. Rule 5 is what shadebounds_
! (evaluationinterface.c:89-101) computes, and that identity is asserted here.
PROGRAM test_bound_rules
  USE iso_c_binding
  USE common_functions, ONLY: apply_bound_rule, BOUND_RULE_CLIP, BOUND_RULE_REFLECT, &
                              BOUND_RULE_RANDOM, BOUND_RULE_WRAP, BOUND_RULE_MIDPOINT
  IMPLICIT NONE
  INTEGER :: fails = 0
  TYPE(C_PTR) :: exp1 = C_NULL_PTR
  REAL(C_DOUBLE), DIMENSION(4) :: lb = (/ -1.0d0, -1.0d0, -1.0d0, 2.0d0 /)
  REAL(C_DOUBLE), DIMENSION(4) :: ub = (/  1.0d0,  1.0d0,  1.0d0, 2.0d0 /)
  REAL(C_DOUBLE), DIMENSION(4) :: parent = (/ 0.5d0, 0.5d0, 0.5d0, 2.0d0 /)
  ! below, above, inside, and a fixed coordinate (lb == ub)
  REAL(C_DOUBLE), DIMENSION(4) :: x0 = (/ -1.4d0, 1.3d0, 0.2d0, 7.0d0 /)
  REAL(C_DOUBLE), DIMENSION(4) :: x
  INTEGER :: i

  x = x0; CALL apply_bound_rule(exp1, BOUND_RULE_CLIP, x, parent, lb, ub)
  CALL expect(x, (/ -1.0d0, 1.0d0, 0.2d0, 2.0d0 /), 'clip')

  x = x0; CALL apply_bound_rule(exp1, BOUND_RULE_REFLECT, x, parent, lb, ub)
  CALL expect(x, (/ -0.6d0, 0.7d0, 0.2d0, 2.0d0 /), 'reflect')
  ! a reflection that lands outside again is clipped: x = -3.5 -> 2*(-1)+3.5 = 1.5 -> 1.0
  x = x0; x(1) = -3.5d0; CALL apply_bound_rule(exp1, BOUND_RULE_REFLECT, x, parent, lb, ub)
  CALL expect(x, (/ 1.0d0, 0.7d0, 0.2d0, 2.0d0 /), 'reflect then clip')
  ! and the same overshoot above the upper bound: x = 3.5 -> 2*1 - 3.5 = -1.5 -> -1.0
  x = x0; x(2) = 3.5d0; CALL apply_bound_rule(exp1, BOUND_RULE_REFLECT, x, parent, lb, ub)
  CALL expect(x, (/ -0.6d0, -1.0d0, 0.2d0, 2.0d0 /), 'reflect then clip, upper bound')

  x = x0; CALL apply_bound_rule(exp1, BOUND_RULE_WRAP, x, parent, lb, ub)
  ! -1.4 -> -1 + modulo(-0.4, 2) = -1 + 1.6 = 0.6 ; 1.3 -> -1 + modulo(2.3, 2) = -0.7
  CALL expect(x, (/ 0.6d0, -0.7d0, 0.2d0, 2.0d0 /), 'wrap')

  x = x0; CALL apply_bound_rule(exp1, BOUND_RULE_MIDPOINT, x, parent, lb, ub)
  ! (lb + parent)/2 = (-1 + 0.5)/2 = -0.25 ; (ub + parent)/2 = 0.75
  CALL expect(x, (/ -0.25d0, 0.75d0, 0.2d0, 2.0d0 /), 'midpoint with the parent')

  ! rule 3: inside the box, the inside coordinate untouched, over many draws
  DO i = 1, 1000
     x = x0; CALL apply_bound_rule(exp1, BOUND_RULE_RANDOM, x, parent, lb, ub)
     IF (x(1) .LT. lb(1) .OR. x(1) .GT. ub(1) .OR. x(2) .LT. lb(2) .OR. x(2) .GT. ub(2)) THEN
        PRINT *, 'test_bound_rules: random reinit outside the box', x(1), x(2); fails = fails + 1; EXIT
     END IF
     IF (x(3) .NE. 0.2d0 .OR. x(4) .NE. 2.0d0) THEN
        PRINT *, 'test_bound_rules: random reinit touched an inside coordinate'; fails = fails + 1; EXIT
     END IF
  END DO

  IF (fails .GT. 0) THEN
     PRINT *, 'test_bound_rules: FAILED', fails
     STOP 1
  END IF
  PRINT *, 'test_bound_rules: PASSED (0 failures)'

CONTAINS
  SUBROUTINE expect(got, want, name)
    REAL(C_DOUBLE), DIMENSION(:), INTENT(IN) :: got, want
    CHARACTER(LEN=*), INTENT(IN) :: name
    IF (ANY(ABS(got - want) .GT. 1.0d-12)) THEN
       PRINT *, 'test_bound_rules: ', name, ' gave', got, ' expected', want
       fails = fails + 1
    END IF
  END SUBROUTINE expect
END PROGRAM test_bound_rules
