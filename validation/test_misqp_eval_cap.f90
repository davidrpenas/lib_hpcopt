! Task 2.9: misqp's evaluation cap needs a floor that depends on the dimension.
!
! misqp cannot take one step without a finite-difference gradient, and that
! gradient costs one evaluation per CONTINUOUS coordinate plus the point
! itself. <evalmax> is a fixed number that knows nothing about the dimension,
! so on a large problem it is smaller than a single gradient (AMIGO B2:
! ncont = 116, <evalmax> = 100) -- and a cap below one gradient does not
! shorten the local search, it makes misqp hand its starting point back
! unchanged every time. That is why the smart-stopping guard had to be armed
! with no evaluation cap at all (LS_NO_EVAL_CAP) when it was added.
!
! misqp_effective_eval_cap puts the floor in, so the guard and misqp's own
! budget test can share ONE number again. It is extracted VERBATIM from
! localsolver.f90 by run_all_tests.sh, like misqp_exit_status next to it.
!
! RED before the fix: there was no function -- evals_per_iter went to misqp's
! own test unchanged and the guard got 0 -- so 100 with ncont 116 stayed 100.
!
!   gfortran -cpp -std=legacy -o t test_misqp_eval_cap.f90 && ./t
MODULE misqp_cap_host
    IMPLICIT NONE
! LS_NO_EVAL_CAP, the "no evaluation cap" sentinel, extracted verbatim from
! localsolver.f90 by run_all_tests.sh together with the function below: the
! test asserts the value the shipped module really uses, not a copy of it.
#include "misqp_eval_cap_decl.inc"
CONTAINS
#include "misqp_eval_cap.inc"
END MODULE misqp_cap_host

PROGRAM test_misqp_eval_cap
    USE misqp_cap_host
    IMPLICIT NONE
    INTEGER :: failures

    failures = 0

    ! The two the task asks for: B2's dimension, the <evalmax> the phase-2
    ! smoke ran with, and the one above the floor.
    CALL check(misqp_effective_eval_cap(100, 116) == 351, &
               'evalmax 100 with ncont 116 is raised to 3*(116+1) = 351')
    CALL check(misqp_effective_eval_cap(1000, 116) == 1000, &
               'evalmax 1000 with ncont 116 is left alone')

    ! The floor is three complete gradients, the same MIN_STEPS_FD = 3 the
    ! nl2sol wrapper uses (localsolvers.c).
    CALL check(misqp_effective_eval_cap(1, 0) == 3, &
               'with no continuous coordinate the floor is still three evaluations')
    CALL check(misqp_effective_eval_cap(5, 4) == 15, &
               'evalmax 5 with ncont 4 is raised to 15')
    CALL check(misqp_effective_eval_cap(15, 4) == 15, &
               'evalmax exactly at the floor is left alone')
    CALL check(misqp_effective_eval_cap(16, 4) == 16, &
               'evalmax one above the floor is left alone')

    ! The MINLP template: dimension 4, three of them integer, so ncont = 1 and
    ! the floor is 6. Neither of the two caps the phase-2 smoke ran with is
    ! below it, which is why the A/B for this task is not applicable there.
    CALL check(misqp_effective_eval_cap(100, 1) == 100, &
               'the MINLP template at evalmax 100 is unaffected')
    CALL check(misqp_effective_eval_cap(1000, 1) == 1000, &
               'the MINLP template at evalmax 1000 is unaffected')

    ! AND 0 IS THE "NO CAP" SENTINEL. It is LS_NO_EVAL_CAP, the number
    ! localsolver.f90 hands lsbudgetreset when only the wall clock should end
    ! the search, so the same integer carried two meanings and the floor
    ! resolved the collision the wrong way: an input asking for no cap came out
    ! with a cap of 3*(ncont+1). One meaning, chosen: not a positive cap is no
    ! cap, and the floor applies only under a cap that exists.
    CALL check(misqp_effective_eval_cap(0, 10) == 0, &
               'evalmax 0 is the no-cap sentinel, not a cap of 33')
    CALL check(misqp_effective_eval_cap(0, 0) == 0, &
               'and that does not depend on the dimension')
    ! Normalised to exactly 0, so a negative cannot travel on as a cap that
    ! every evaluation counter is already past.
    CALL check(misqp_effective_eval_cap(-1, 10) == 0, &
               'a negative evalmax becomes the sentinel, not a negative cap')
    ! The other direction, which is the one the floor exists for: a cap that
    ! does exist is never turned into "no cap", however small.
    CALL check(misqp_effective_eval_cap(1, 116) == 351, &
               'an evalmax of 1 is a cap, raised to the floor and not to zero')
    ! And the sentinel is the number localsolver.f90 really uses for "no cap",
    ! extracted with the function rather than written out here.
    CALL check(LS_NO_EVAL_CAP == 0, &
               'LS_NO_EVAL_CAP is still 0, which is what the tests above assume')

    WRITE (*,*)
    IF (failures == 0) THEN
        WRITE (*,'(A)') 'PASSED (0 failures)'
    ELSE
        WRITE (*,'(A,I0,A)') 'FAILED (', failures, ' failures)'
        CALL EXIT(1)
    END IF

CONTAINS

    SUBROUTINE check(cond, what)
        LOGICAL, INTENT(IN) :: cond
        CHARACTER(LEN=*), INTENT(IN) :: what
        IF (cond) THEN
            WRITE (*,'(A,A)') '  ok   : ', what
        ELSE
            WRITE (*,'(A,A)') '  FAIL : ', what
            failures = failures + 1
        END IF
    END SUBROUTINE check

END PROGRAM test_misqp_eval_cap
