PROGRAM test_rand_index
  USE common_functions
  USE iso_c_binding
  IMPLICIT NONE
  INTEGER :: fails = 0
  IF (rand_index(0.0_C_DOUBLE, 5) .NE. 1) fails = fails + 1
  IF (rand_index(0.999999999_C_DOUBLE, 5) .NE. 5) fails = fails + 1
  IF (rand_index(1.0_C_DOUBLE, 5) .NE. 5) fails = fails + 1
  IF (rand_index(0.3_C_DOUBLE, 1) .NE. 1) fails = fails + 1
  IF (rand_index(0.5_C_DOUBLE, 4) .NE. 2) fails = fails + 1
  ! generate_settings_coshade maps the draw onto lower..upper with
  ! lower + rand_index(r, upper-lower+1) - 1. Pin both ends of that mapping:
  ! r == 0 must give lower (CEILING(r*span) gave lower only here) and r just
  ! below 1 must give upper, never upper+1 (which CEILING did).
  IF (10 + rand_index(0.0_C_DOUBLE, 50 - 10 + 1) - 1 .NE. 10) fails = fails + 1
  IF (10 + rand_index(0.999999999_C_DOUBLE, 50 - 10 + 1) - 1 .NE. 50) fails = fails + 1
  IF (fails .GT. 0) THEN
     PRINT *, 'test_rand_index: FAILED', fails
     STOP 1
  END IF
  PRINT *, 'test_rand_index: PASSED (0 failures)'
END PROGRAM
