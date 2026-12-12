! Checks that the constraint vector eSS builds is the one the rest of the code
! expects: neq + ineq long.
!
! CL and CU are built by init_inequality_constraints, which prepends one slot
! per equality constraint to whatever <cl>/<cu> declared, so they are neq+ineq
! long. The C side of the evaluation writes ineq+neq entries into nlc. ssm_evalfc
! allocated it with problem1%ineq alone, so on a problem with equalities two
! things happened at once: the C side ran neq doubles past the end of the
! allocation, and ssm_penalty_function -- which computes nothing unless
! size(nlc) matches size(CU) -- silently returned 0, scoring every point as
! feasible however far outside the constraints it was.
!
! Both halves are checked below against the real module. The sizes are the ones
! in the shipped inputs/TEMPLATE_CONSTRAINTS_EXAMPLE.xml: 4 equalities and 1
! inequality. -fcheck=bounds is what turns the undersized allocation into a
! failure rather than silence.
!
!   gcc -c test_nlc_stubs.c
!   gfortran -fcheck=bounds -std=legacy -cpp -o t scattersearchtypes.f90 \
!            common_functions.f90 funcevalinterface.f90 test_nlc_penalty.f90 \
!            test_nlc_stubs.o && ./t
PROGRAM test_nlc_penalty
    USE iso_c_binding
    USE scattersearchtypes
    USE funcevalinterface
    IMPLICIT NONE
    INTEGER, PARAMETER :: DP = SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)
    INTEGER, PARAMETER :: NEQ = 4, INEQ = 1, NCONST = NEQ + INEQ, NVAR = 6
    REAL(KIND=DP), DIMENSION(:), ALLOCATABLE :: c_L, c_U, nlc_right, nlc_short, x
    REAL(KIND=DP) :: pen_right, pen_short, tolc, MINF
    TYPE(problem) :: problem1
    TYPE(opts) :: opts1
    TYPE(outfuction) :: outt
    TYPE(C_PTR) :: exp1
    TYPE(C_FUNPTR) :: fitnessfunction
    INTEGER :: failures

    failures = 0
    tolc = REAL(1.0d-5, KIND=DP)
    MINF = -HUGE(REAL(1.0d0, KIND=DP))

    ! ------------------------------------------------------------------
    ! 1. the penalty function on its own
    ! ------------------------------------------------------------------
    ! CL/CU as init_inequality_constraints leaves them: neq zero-width slots for
    ! the equalities, then the declared inequality bound (<cu> 4, <cl> -inf)
    ALLOCATE(c_L(NCONST), c_U(NCONST))
    c_L = REAL(0.0d0, KIND=DP)
    c_U = REAL(0.0d0, KIND=DP)
    c_L(NCONST) = MINF
    c_U(NCONST) = REAL(4.0d0, KIND=DP)

    ! A clearly infeasible point: equality 4 off by 2, inequality over by 6
    ALLOCATE(nlc_right(NCONST))
    nlc_right = REAL(0.0d0, KIND=DP)
    nlc_right(4) = REAL(2.0d0, KIND=DP)
    nlc_right(5) = REAL(10.0d0, KIND=DP)

    ! The same point through a vector sized with ineq alone, which is all the
    ! old allocation had room for
    ALLOCATE(nlc_short(INEQ))
    nlc_short = REAL(0.0d0, KIND=DP)

    WRITE (*,'(A)') 'calling ssm_penalty_function with a full-length nlc'
    FLUSH(6)
    pen_right = ssm_penalty_function(nlc_right, c_L, c_U, tolc)
    WRITE (*,'(A)') 'calling ssm_penalty_function with an ineq-length nlc'
    FLUSH(6)
    pen_short = ssm_penalty_function(nlc_short, c_L, c_U, tolc)

    WRITE (*,'(A,I0,A,I0)') 'constraints: neq = ', NEQ, ', ineq = ', INEQ
    WRITE (*,'(A,F8.3)') 'penalty, nlc sized nconst : ', pen_right
    WRITE (*,'(A,F8.3)') 'penalty, nlc sized ineq   : ', pen_short

    CALL check(SIZE(c_U) == NCONST, 'CL/CU are neq+ineq long, not ineq long')
    CALL check(pen_right > tolc, 'an infeasible point is penalised when nlc is nconst long')
    CALL check(ABS(pen_right - REAL(6.0d0, KIND=DP)) < REAL(1.0d-9, KIND=DP), &
               'the penalty is the largest violation (10 against an upper bound of 4)')
    CALL check(pen_short == REAL(0.0d0, KIND=DP), &
               'sized with ineq alone the same point is scored feasible')

    ! ------------------------------------------------------------------
    ! 2. the same problem through the real ssm_evalfc
    ! ------------------------------------------------------------------
    ! test_nlc_stubs.c stands in for the C evaluation and writes the same
    ! ineq+neq entries the real one writes. Undersized, the assignment of nlc
    ! into outt%nlc is a shape mismatch and -fcheck=bounds stops here.
    exp1 = C_NULL_PTR
    fitnessfunction = C_NULL_FUNPTR

    problem1%int_var = 0
    problem1%bin_var = 0
    problem1%ineq = INEQ
    problem1%neq = NEQ
    ALLOCATE(problem1%XL(NVAR), problem1%XU(NVAR))
    problem1%XL = REAL(0.0d0, KIND=DP)
    problem1%XU = REAL(1.0d0, KIND=DP)
    ALLOCATE(problem1%CL(NCONST), problem1%CU(NCONST))
    problem1%CL = c_L
    problem1%CU = c_U

    opts1%useroptions%tolc = tolc
    opts1%useroptions%weight = 1

    ALLOCATE(x(NVAR))
    x = REAL(0.5d0, KIND=DP)

    outt = ssm_evalfc(exp1, fitnessfunction, x, problem1, opts1, NCONST, 0)

    CALL check(ALLOCATED(outt%nlc), 'ssm_evalfc reports a constraint vector')
    IF (ALLOCATED(outt%nlc)) THEN
        CALL check(SIZE(outt%nlc) == NCONST, 'it is nconst long')
        CALL check(ABS(outt%nlc(4) - REAL(2.0d0, KIND=DP)) < REAL(1.0d-9, KIND=DP) .AND. &
                   ABS(outt%nlc(5) - REAL(10.0d0, KIND=DP)) < REAL(1.0d-9, KIND=DP), &
                   'it carries every value the evaluation wrote')
    END IF
    CALL check(ABS(outt%pena - REAL(6.0d0, KIND=DP)) < REAL(1.0d-9, KIND=DP), &
               'and the infeasible point is penalised end to end')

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

END PROGRAM test_nlc_penalty
