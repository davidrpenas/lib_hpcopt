! validation/test_coshade_np0.f90 -- layer 1c.
! The size of the shared initial population:
!   by evaluations         NP0 = 18*nvar
!   by time                NP0 = min(18*nvar, floor(0.10*maxtime/t_eval))   (no NPROC factor:
!                          the bound is ONE worker generation, NP0 evaluations on one rank)
!   floor                  NP0 >= 30 (three probe-sized generator blocks), rule 3 when it acts.
! And the probe mean over every rank, value 1 of each rank discarded (JIT / model load).
PROGRAM test_coshade_np0
  USE iso_c_binding
  USE coshade_init
  IMPLICIT NONE
  INTEGER :: fails = 0, np0, rule
  REAL(C_DOUBLE) :: times(20)
  INTEGER :: i

  ! maxtime unset (sentinel 1e12 or -1): evaluations, 18*nvar
  CALL coshade_initial_population_size(100, 1.0d12, 0.1d0, np0, rule)
  CALL expect(np0, rule, 1800, 1, 'sentinel 1e12 -> evaluations')
  CALL coshade_initial_population_size(100, -1.0d0, 0.1d0, np0, rule)
  CALL expect(np0, rule, 1800, 1, 'maxtime -1 -> evaluations')
  ! time binds: floor(0.10*3600/12) = 30 < 1800 and not below the floor 30
  CALL coshade_initial_population_size(100, 3600.0d0, 12.0d0, np0, rule)
  CALL expect(np0, rule, 30, 2, 'time rule at the floor value')
  ! time binds well above the floor: floor(0.10*10800/1.0) = 1080 (B1-like, 3 h;
  ! t_eval 1.0 and not 1.2 so the quotient is exact and FLOOR cannot land on 899)
  CALL coshade_initial_population_size(1759, 10800.0d0, 1.0d0, np0, rule)
  CALL expect(np0, rule, 1080, 2, 'B1 3 h -> 1080 (below nvar, no nvar floor any more)')
  ! time does not bind: 0.10*3600/0.1 = 3600 > 1800, so 18*nvar stands AND
  ! THE RULE STAYS 1 -- the rule names the bound that actually bound.
  CALL coshade_initial_population_size(100, 3600.0d0, 0.1d0, np0, rule)
  CALL expect(np0, rule, 1800, 1, 'time does not bind -> evaluations rule')
  ! floor: floor(0.10*100/12) = 0 -> raised to 30, rule 3
  CALL coshade_initial_population_size(100, 100.0d0, 12.0d0, np0, rule)
  CALL expect(np0, rule, 30, 3, 'floor 30')
  ! t_eval 0 (a probe faster than the clock): treated as evaluations rule
  CALL coshade_initial_population_size(10, 60.0d0, 0.0d0, np0, rule)
  CALL expect(np0, rule, 180, 1, 't_eval 0 -> evaluations')
  ! a tiny problem under the evaluations rule is also raised to the floor
  CALL coshade_initial_population_size(1, 1.0d12, 0.0d0, np0, rule)
  CALL expect(np0, rule, 30, 3, '18*1 = 18 -> floor 30')

  ! ---- the mean: 2 ranks x 10 values, rank-major, value 1 of each rank skipped
  DO i = 1, 10
     times(i) = REAL(i, C_DOUBLE)            ! rank 1: 1..10, kept 2..10, sum 54
     times(10 + i) = 2.0d0 * REAL(i, C_DOUBLE) ! rank 2: 2..20, kept 4..20, sum 108
  END DO
  times(1) = 100.0d0; times(11) = 100.0d0    ! the JIT-like first calls must not count
  IF (ABS(coshade_probe_mean(times, 10, 2) - 162.0d0 / 18.0d0) .GT. 1.0d-12) CALL bad('mean over 2 ranks, first of each skipped')
  ! one rank: the old single-rank behaviour, with the mean
  IF (ABS(coshade_probe_mean(times(1:10), 10, 1) - 6.0d0) .GT. 1.0d-12) CALL bad('one rank -> mean of 2..10 = 6')
  ! order inside a rank does not matter beyond value 1
  times(2:10) = (/ 5.0d0, 1.0d0, 9.0d0, 3.0d0, 7.0d0, 2.0d0, 8.0d0, 4.0d0, 6.0d0 /)
  IF (ABS(coshade_probe_mean(times(1:10), 10, 1) - 5.0d0) .GT. 1.0d-12) CALL bad('mean is order independent')
  ! n = 2: one value per rank survives
  times(1:4) = (/ 100.0d0, 3.0d0, 100.0d0, 5.0d0 /)
  IF (ABS(coshade_probe_mean(times(1:4), 2, 2) - 4.0d0) .GT. 1.0d-12) CALL bad('n = 2 -> mean of the second values')
  ! n = 1: nothing to skip, every value counts
  times(1:2) = (/ 3.0d0, 5.0d0 /)
  IF (ABS(coshade_probe_mean(times(1:2), 1, 2) - 4.0d0) .GT. 1.0d-12) CALL bad('n = 1 -> plain mean')
  ! a zero-length array: answer 0 instead of reading it
  IF (coshade_probe_mean(times(1:0), 10, 2) .NE. 0.0d0) CALL bad('empty times -> 0')
  ! n*nranks larger than the array: clamp to the ranks that fit (here 1 of 2)
  DO i = 1, 10
     times(i) = REAL(i, C_DOUBLE)
  END DO
  times(1) = 100.0d0
  IF (ABS(coshade_probe_mean(times(1:10), 10, 2) - 6.0d0) .GT. 1.0d-12) CALL bad('n*nranks > SIZE(times) is clamped to whole ranks')

  IF (fails .GT. 0) THEN
     PRINT *, 'test_coshade_np0: FAILED', fails
     STOP 1
  END IF
  PRINT *, 'test_coshade_np0: PASSED (0 failures)'
CONTAINS
  SUBROUTINE expect(got, gotrule, want, wantrule, name)
    INTEGER, INTENT(IN) :: got, gotrule, want, wantrule
    CHARACTER(LEN=*), INTENT(IN) :: name
    IF (got .NE. want .OR. gotrule .NE. wantrule) THEN
       PRINT *, 'test_coshade_np0: ', name, ' gave', got, gotrule, ' expected', want, wantrule
       fails = fails + 1
    END IF
  END SUBROUTINE expect
  SUBROUTINE bad(what)
    CHARACTER(LEN=*), INTENT(IN) :: what
    PRINT *, 'test_coshade_np0: ', what
    fails = fails + 1
  END SUBROUTINE bad
END PROGRAM test_coshade_np0
