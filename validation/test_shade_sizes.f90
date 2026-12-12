! S1/S9: the SHADE sizes derived from the population size NP must be the ones
! eLSHADE+ uses, because they are what the kernel reads every generation:
!   H     = 5                    (eLSHADEplus_defaults.m:30) -- one memory slot
!                                is written per generation, so H = NP/10 (208 on
!                                B2) means the memory never turns over.
!   pbest = max(round(0.1*NP),2) (eLSHADEplus.m:609) -- round, not CEILING.
!   arch  = ceil(1.4*NP)         (eLSHADEplus.m:508)  -- ceil, not truncation.
! The last two differ from the old Fortran by at most one slot, but they are
! recomputed on every LPSR shrink, so the drift is systematic, not incidental.
PROGRAM test_shade_sizes
  USE common_functions, ONLY: shade_derived_sizes, SHADE_MEMORY_SIZE
  IMPLICIT NONE
  INTEGER :: fails = 0

  ! NP = 8: round(0.8) = 1, so the MAX(2, .) floor is what answers; ceil(11.2).
  CALL check(8,    5, 2,   12)
  ! NP = 40: round(4.0) = 4 exactly. 1.4 is not representable in binary, but
  ! 1.4d0*40 is EXACTLY 56.0 in IEEE double -- the product rounds to the nearest
  ! representable value and that is 56 -- so ceil() and CEILING() give 56, not
  ! 57. The case is here because a formula that added a slack term, or one that
  ! worked in single precision, would give 57.
  CALL check(40,   5, 4,   56)
  ! NP = 18*116 = 2088, the B2 refset: round(208.8) = 209 (CEILING agrees here),
  ! ceil(2923.2) = 2924 (truncation gave 2923), and H stays 5 where the old
  ! formula gave 208.
  CALL check(2088, 5, 209, 2924)

  IF (SHADE_MEMORY_SIZE .NE. 5) THEN
     PRINT *, 'test_shade_sizes: SHADE_MEMORY_SIZE is', SHADE_MEMORY_SIZE, 'not 5'
     fails = fails + 1
  END IF

  IF (fails .GT. 0) THEN
     PRINT *, 'test_shade_sizes: FAILED', fails
     STOP 1
  END IF
  PRINT *, 'test_shade_sizes: PASSED (0 failures)'

CONTAINS

  SUBROUTINE check(np, h_exp, pbest_exp, arch_exp)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: np, h_exp, pbest_exp, arch_exp
    INTEGER :: h, pbest, arch

    CALL shade_derived_sizes(np, h, pbest, arch)
    IF (h .NE. h_exp) THEN
       PRINT *, 'test_shade_sizes: NP', np, 'H', h, 'expected', h_exp
       fails = fails + 1
    END IF
    IF (pbest .NE. pbest_exp) THEN
       PRINT *, 'test_shade_sizes: NP', np, 'pbest', pbest, 'expected', pbest_exp
       fails = fails + 1
    END IF
    IF (arch .NE. arch_exp) THEN
       PRINT *, 'test_shade_sizes: NP', np, 'arch', arch, 'expected', arch_exp
       fails = fails + 1
    END IF
  END SUBROUTINE check

END PROGRAM test_shade_sizes
