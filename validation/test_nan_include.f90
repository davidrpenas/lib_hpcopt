! Checks that an evaluation which comes back as NaN or infinity is marked as a
! failed evaluation instead of entering the refset as a number.
!
! ssm_evalfc decides that with
!
!     if ((value1 .eq. INF ) .or. ( value1 .eq. NAN ))
!
! and `value1 .eq. NAN` is never true: under IEEE every comparison against a NaN
! is false, including the one against NAN itself. So the guard caught +infinity
! and nothing else, and a NaN cost was included with outt%include = 1. The same
! mistake was fixed in dhc, nlopt, shade, shade2, coshade and cmaes in earlier
! rounds; ssm_evalfc was the last site.
!
! The stub in test_nlc_stubs.c returns whatever this asks it for, so the real
! ssm_evalfc is the thing under test.
!
!   gcc -c test_nlc_stubs.c
!   gfortran -std=legacy -cpp -o t scattersearchtypes.f90 common_functions.f90 \
!            funcevalinterface.f90 test_nan_include.f90 test_nlc_stubs.o && ./t
PROGRAM test_nan_include
    USE iso_c_binding
    USE scattersearchtypes
    USE funcevalinterface
    IMPLICIT NONE
    INTEGER, PARAMETER :: DP = SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)
    INTEGER, PARAMETER :: NVAR = 4
    INTEGER, PARAMETER :: STUB_FINITE = 0, STUB_NAN = 1, STUB_PINF = 2, STUB_MINF = 3
    REAL(KIND=DP), DIMENSION(:), ALLOCATABLE :: x
    TYPE(problem) :: problem1
    TYPE(opts) :: opts1
    TYPE(outfuction) :: outt
    TYPE(C_PTR) :: exp1
    TYPE(C_FUNPTR) :: fitnessfunction
    INTEGER :: failures

    failures = 0
    exp1 = C_NULL_PTR
    fitnessfunction = C_NULL_FUNPTR

    problem1%int_var = 0
    problem1%bin_var = 0
    problem1%ineq = 0
    problem1%neq = 0
    ALLOCATE(problem1%XL(NVAR), problem1%XU(NVAR))
    problem1%XL = REAL(0.0d0, KIND=DP)
    problem1%XU = REAL(1.0d0, KIND=DP)
    opts1%useroptions%tolc = REAL(1.0d-5, KIND=DP)
    opts1%useroptions%weight = 1

    ALLOCATE(x(NVAR))
    x = REAL(0.5d0, KIND=DP)

    CALL check(include_for(STUB_FINITE) == 1, 'a finite cost is included')
    CALL check(include_for(STUB_NAN) == 0, 'a NaN cost is not included')
    CALL check(include_for(STUB_PINF) == 0, 'a +infinite cost is not included')
    CALL check(include_for(STUB_MINF) == 0, 'a -infinite cost is not included')

    WRITE (*,*)
    IF (failures == 0) THEN
        WRITE (*,'(A)') 'PASSED (0 failures)'
    ELSE
        WRITE (*,'(A,I0,A)') 'FAILED (', failures, ' failures)'
        CALL EXIT(1)
    END IF

CONTAINS

    INTEGER FUNCTION include_for(mode)
        INTEGER, INTENT(IN) :: mode
        INTEGER :: m
        m = mode
        CALL stub_set_mode(m)
        outt = ssm_evalfc(exp1, fitnessfunction, x, problem1, opts1, 0, 0)
        include_for = outt%include
        CALL destroy_outfuction(outt)
    END FUNCTION include_for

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

END PROGRAM test_nan_include
