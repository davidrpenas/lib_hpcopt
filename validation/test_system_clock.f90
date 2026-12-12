! validation/test_system_clock.f90 -- block 1at, with test_system_clock_main.c.
!
! The two readings of SYSTEM_CLOCK that ScatterSearch and shade can make, as C
! functions: the main program compares them with CLOCK_MONOTONIC, the clock the
! anytime record and the sequential build's run-time guard read. gfortran takes
! both the resolution and the range of SYSTEM_CLOCK from the KIND of each
! argument separately, so each reading asks for its rate with an argument of
! its own kind -- exactly as scattersearch.f90 and shade.f90 must.
SUBROUTINE sysclock_k8(count, rate) BIND(C, NAME="sysclock_k8")
    USE ISO_C_BINDING
    IMPLICIT NONE
    INTEGER(C_INT64_T), INTENT(OUT) :: count, rate
    INTEGER(KIND=8) :: c, r
    CALL SYSTEM_CLOCK(count_rate=r)
    CALL SYSTEM_CLOCK(count=c)
    count = c
    rate = r
END SUBROUTINE sysclock_k8

SUBROUTINE sysclock_k4(count, rate) BIND(C, NAME="sysclock_k4")
    USE ISO_C_BINDING
    IMPLICIT NONE
    INTEGER(C_INT64_T), INTENT(OUT) :: count, rate
    INTEGER :: c, r
    CALL SYSTEM_CLOCK(count_rate=r)
    CALL SYSTEM_CLOCK(count=c)
    count = c
    rate = r
END SUBROUTINE sysclock_k4
