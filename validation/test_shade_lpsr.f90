! S2/S9: linear population size reduction (LPSR) must follow the budget that
! binds, evaluations or time. eLSHADE+ picks the branch by which stop criterion
! the user gave (eLSHADEplus.m:694-699):
!   NPnext = ceil((NPmin-NP0)*toc/maxtime      + NP0)   when maxtime is given
!   NPnext = ceil((NPmin-NP0)*nfuneval/maxeval + NP0)   otherwise
!   NP     = max(NPmin, NPnext),  NPmin = 4
! The Fortran had only the time branch, and problem_specifications fills an
! unset budget with 1e12 -- so on an evaluation-only run maxtime was 1e12, the
! ratio was ~0 and the population never shrank at all: the whole of LPSR was
! dead on every run configured by evaluations. That is what the eval-bound case
! below pins: with half the evaluation budget spent the size must be 1046, not
! the initial 2088.
PROGRAM test_shade_lpsr
  USE iso_c_binding
  USE common_functions, ONLY: shade_next_population_size, SHADE_MIN_POPULATION
  IMPLICIT NONE

  INTEGER :: fails = 0
  ! What problem_specifications writes into the budget the user left unset.
  REAL(C_DOUBLE), PARAMETER :: TIME_INF = 1.0d12
  INTEGER(C_LONG_LONG), PARAMETER :: EVAL_INF = 1000000000000_C_LONG_LONG
  INTEGER, PARAMETER :: NP0 = 2088          ! the B2 refset, 18*116
  INTEGER, PARAMETER :: NPMIN = 4

  ! ---------------------------------------------------------------- time-bound
  ! maxeval effectively infinite, half the wall clock gone:
  !   ceil((4-2088)*0.5 + 2088) = ceil(1046.0) = 1046
  CALL check('time-bound, half the clock', &
       NP0, NPMIN, 50.0_C_DOUBLE, 100.0_C_DOUBLE, 0_C_LONG, EVAL_INF, 1046)

  ! ---------------------------------------------------------------- eval-bound
  ! maxtime effectively infinite, half the evaluation budget gone. Same 1046.
  ! Before the fix this returned 2088 (the time ratio is 1e-12 and the eval
  ! ratio was never looked at).
  CALL check('eval-bound, half the evaluations', &
       NP0, NPMIN, 1.0_C_DOUBLE, TIME_INF, 500000_C_LONG, 1000000_C_LONG_LONG, 1046)

  ! The eval branch must keep working when the two budgets disagree: whichever
  ! is closer to exhaustion is the one that drives the size.
  CALL check('both finite, evaluations bind', &
       NP0, NPMIN, 10.0_C_DOUBLE, 100.0_C_DOUBLE, 750000_C_LONG, 1000000_C_LONG_LONG, 525)
  CALL check('both finite, time binds', &
       NP0, NPMIN, 75.0_C_DOUBLE, 100.0_C_DOUBLE, 100000_C_LONG, 1000000_C_LONG_LONG, 525)

  ! ------------------------------------------------------------ no budget at all
  ! Both sentinels: nothing has been consumed in any meaningful sense, so the
  ! population stays at NP0 rather than collapsing to NPMIN.
  CALL check('both budgets effectively infinite', &
       NP0, NPMIN, 1.0_C_DOUBLE, TIME_INF, 1000_C_LONG, EVAL_INF, NP0)
  ! A budget stored as <= 0 (the value problem_specifications starts from) must
  ! not divide: its ratio is 0, not -infinity and not a trap.
  CALL check('non-positive budgets contribute nothing', &
       NP0, NPMIN, 10.0_C_DOUBLE, -1.0_C_DOUBLE, 1000_C_LONG, -1_C_LONG_LONG, NP0)

  ! ------------------------------------------------------------------- clamping
  CALL check('budget exhausted', &
       NP0, NPMIN, 100.0_C_DOUBLE, 100.0_C_DOUBLE, 0_C_LONG, EVAL_INF, NPMIN)
  CALL check('budget overrun clamps at NPMIN', &
       NP0, NPMIN, 500.0_C_DOUBLE, 100.0_C_DOUBLE, 0_C_LONG, EVAL_INF, NPMIN)
  CALL check('evaluation budget overrun clamps at NPMIN', &
       NP0, NPMIN, 1.0_C_DOUBLE, TIME_INF, 4000000_C_LONG, 1000000_C_LONG_LONG, NPMIN)
  ! A population that starts below NPMIN is never grown by the clamp either way.
  CALL check('small population, exhausted', &
       5, NPMIN, 100.0_C_DOUBLE, 100.0_C_DOUBLE, 0_C_LONG, EVAL_INF, NPMIN)
  ! np_max below np_min: the upper clamp wins. np_max is the population the
  ! caller holds and np_min only the size LPSR shrinks towards, so the answer is
  ! 3, never the floor of 4 -- a refset of 3 resized up to 4 would be read past
  ! its end. Nothing has been consumed here, so it is the clamp under test and
  ! not the linear term.
  CALL check('population already smaller than NPMIN is never grown', &
       3, NPMIN, 0.0_C_DOUBLE, 100.0_C_DOUBLE, 0_C_LONG, EVAL_INF, 3)
  CALL check('population smaller than NPMIN, budget exhausted', &
       3, NPMIN, 100.0_C_DOUBLE, 100.0_C_DOUBLE, 0_C_LONG, EVAL_INF, 3)

  ! ------------------------------------------------------------------ CEILING
  ! A fraction small enough that the linear term is a fraction of one slot:
  ! CEILING keeps the size at NP0 instead of rounding it down a slot early.
  CALL check('fraction too small to cost a slot', &
       NP0, NPMIN, 1.0d-9 * 100.0_C_DOUBLE, 100.0_C_DOUBLE, 0_C_LONG, EVAL_INF, NP0)
  ! Just about one slot: CEILING gives NP0 or NP0-1 depending on how the ratio
  ! rounds, and never two slots.
  CALL check_range('about one slot gone', &
       NP0, NPMIN, 1.0_C_DOUBLE, 2084.0_C_DOUBLE, 0_C_LONG, EVAL_INF, NP0-1, NP0)

  CALL check_monotone()

  IF (SHADE_MIN_POPULATION .NE. 4) THEN
     PRINT *, 'test_shade_lpsr: SHADE_MIN_POPULATION is', SHADE_MIN_POPULATION, 'not 4'
     fails = fails + 1
  END IF

  IF (fails .GT. 0) THEN
     PRINT *, 'test_shade_lpsr: FAILED', fails
     STOP 1
  END IF
  PRINT *, 'test_shade_lpsr: PASSED (0 failures)'

CONTAINS

  SUBROUTINE check(name, np_max, np_min, elapsed, maxtime, nfuneval, maxeval, expected)
    IMPLICIT NONE
    CHARACTER(LEN=*), INTENT(IN) :: name
    INTEGER, INTENT(IN) :: np_max, np_min, expected
    REAL(C_DOUBLE), INTENT(IN) :: elapsed, maxtime
    INTEGER(C_LONG), INTENT(IN) :: nfuneval
    INTEGER(C_LONG_LONG), INTENT(IN) :: maxeval
    INTEGER :: got

    got = shade_next_population_size(np_max, np_min, elapsed, maxtime, nfuneval, maxeval)
    IF (got .NE. expected) THEN
       PRINT *, 'test_shade_lpsr: ', name, ' gave', got, 'expected', expected
       fails = fails + 1
    END IF
  END SUBROUTINE check

  SUBROUTINE check_range(name, np_max, np_min, elapsed, maxtime, nfuneval, maxeval, lo, hi)
    IMPLICIT NONE
    CHARACTER(LEN=*), INTENT(IN) :: name
    INTEGER, INTENT(IN) :: np_max, np_min, lo, hi
    REAL(C_DOUBLE), INTENT(IN) :: elapsed, maxtime
    INTEGER(C_LONG), INTENT(IN) :: nfuneval
    INTEGER(C_LONG_LONG), INTENT(IN) :: maxeval
    INTEGER :: got

    got = shade_next_population_size(np_max, np_min, elapsed, maxtime, nfuneval, maxeval)
    IF ((got .LT. lo) .OR. (got .GT. hi)) THEN
       PRINT *, 'test_shade_lpsr: ', name, ' gave', got, 'expected between', lo, 'and', hi
       fails = fails + 1
    END IF
  END SUBROUTINE check_range

  ! LPSR is a shrink: the size it returns must never grow as the budget is
  ! consumed, on either branch. A non-monotone step would hand the kernel a
  ! refset larger than the one it holds and index past the end of it.
  SUBROUTINE check_monotone()
    IMPLICIT NONE
    INTEGER :: i, got, prev
    REAL(C_DOUBLE) :: t

    prev = NP0 + 1
    DO i = 0, 1000
       t = REAL(i, C_DOUBLE) / 1000.0_C_DOUBLE
       got = shade_next_population_size(NP0, NPMIN, t, 1.0_C_DOUBLE, 0_C_LONG, EVAL_INF)
       IF (got .GT. prev) THEN
          PRINT *, 'test_shade_lpsr: time branch not monotone at step', i, got, prev
          fails = fails + 1
       END IF
       prev = got
    END DO
    IF (prev .NE. NPMIN) THEN
       PRINT *, 'test_shade_lpsr: time branch ended at', prev, 'not', NPMIN
       fails = fails + 1
    END IF

    prev = NP0 + 1
    DO i = 0, 1000
       got = shade_next_population_size(NP0, NPMIN, 1.0_C_DOUBLE, TIME_INF, &
                                        INT(i, C_LONG) * 1000_C_LONG, 1000000_C_LONG_LONG)
       IF (got .GT. prev) THEN
          PRINT *, 'test_shade_lpsr: eval branch not monotone at step', i, got, prev
          fails = fails + 1
       END IF
       prev = got
    END DO
    IF (prev .NE. NPMIN) THEN
       PRINT *, 'test_shade_lpsr: eval branch ended at', prev, 'not', NPMIN
       fails = fails + 1
    END IF
  END SUBROUTINE check_monotone

END PROGRAM test_shade_lpsr
