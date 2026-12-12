! misqp's own success/failure test used
!
!     if ((fval .NE. NAN) .AND. (fval .NE. INF ) ...)
!
! to decide exitflag. Under IEEE, a comparison against NaN is always false --
! including `fval .NE. NAN` itself -- so that half of the guard was always
! TRUE and never caught a NaN cost. `fval .NE. INF` only ever caught
! +infinity (INF here is DBL_MAX, set by setdblmax) and had no guard against
! -infinity at all. So a misqp run whose cost came back NaN, +infinite or
! -infinite reported exitflag = 1 (success). The same mistake was already
! fixed at the other site that used it, ssm_evalfc (test_nan_include.f90);
! this was the last one left, inside call_misqp's own exitflag logic.
!
! misqp_exit_status(fval) is that logic, pulled out of call_misqp into its own
! function and extracted here VERBATIM from localsolver.f90 by
! run_all_tests.sh: a copy of the function would stay green while the shipped
! one rotted.
!
!   gfortran -cpp -std=legacy -o t scattersearchtypes.f90 \
!            test_misqp_exitflag.f90 && ./t
MODULE misqp_exit_host
    USE scattersearchtypes
    IMPLICIT NONE
CONTAINS
#include "misqp_exit_status.inc"
END MODULE misqp_exit_host

PROGRAM test_misqp_exitflag
    USE, INTRINSIC :: IEEE_ARITHMETIC
    USE scattersearchtypes
    USE misqp_exit_host
    IMPLICIT NONE
    INTEGER, PARAMETER :: DP = SELECTED_REAL_KIND(P=PRECISION_D, R=RANGE_D)
    INTEGER, PARAMETER :: EXIT_OK = 1, EXIT_FAIL = -1
    REAL(KIND=DP) :: nan_val, pinf_val, minf_val
    INTEGER :: failures

    failures = 0
    nan_val  = IEEE_VALUE(nan_val,  IEEE_QUIET_NAN)
    pinf_val = IEEE_VALUE(pinf_val, IEEE_POSITIVE_INF)
    minf_val = IEEE_VALUE(minf_val, IEEE_NEGATIVE_INF)

    ! RED before the fix: `fval .NE. NAN` and `fval .NE. INF` are both TRUE
    ! for NaN and for +/-infinity, so all four of these used to report
    ! EXIT_OK instead of EXIT_FAIL.
    CALL check(misqp_exit_status(nan_val)  == EXIT_FAIL, 'NaN reports the failure code')
    CALL check(misqp_exit_status(pinf_val) == EXIT_FAIL, '+infinity reports the failure code')
    CALL check(misqp_exit_status(minf_val) == EXIT_FAIL, '-infinity reports the failure code')

    CALL check(misqp_exit_status(0.0_DP)     == EXIT_OK, 'a finite value at zero reports success')
    CALL check(misqp_exit_status(123.456_DP) == EXIT_OK, 'an ordinary positive value reports success')
    CALL check(misqp_exit_status(-987.0_DP)  == EXIT_OK, 'a negative finite value reports success')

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
            WRITE (*,'(A,A)') 'ok  : ', what
        ELSE
            WRITE (*,'(A,A)') 'FAIL: ', what
            failures = failures + 1
        END IF
    END SUBROUTINE check

END PROGRAM test_misqp_exitflag
