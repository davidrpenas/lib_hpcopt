! Two things about the FINAL refinement, the one finalize_algorithm runs once the
! run is over.
!
! 1. It recorded its improved solution with
!
!        xbest = outfunct%value
!
!    and outfuction%value is the scalar cost -- %x is the vector. Fortran
!    broadcasts the scalar, so xbest came out as dim copies of the cost while
!    fbest stayed correct: a run reporting a plausible f next to a solution that
!    is not one. In sacess that vector is then sent to the other processes.
!
! 2. It dispatched on opts1%localoptions%solver, which in shade is whatever the
!    roulette picked last, and it ran on any fin < 4 -- including fin == 3, the
!    run that already reached the value to reach. eLSHADEplus.m:866-914 runs
!    local_finish and only when fin < 3.
!
! (1) is exercised directly against the real type from scattersearchtypes.f90.
! (2) is exercised against the REAL finalize_algorithm, extracted verbatim from
! scattersearchfunctions.f90 by run_all_tests.sh -- a copy of the gate would stay
! green while the shipped one rotted. call_local_solver and ssm_evalfc are
! stubbed here; the stub records the solver string it was handed.
!
! WHAT THIS FILE STILL CANNOT SEE. It starts from an opts1 it fills in itself,
! so it covers finalize_algorithm and initlocaloptions, not the chain that
! reaches them: <finish> in the XML -> input_module.c -> chargelocaloptions ->
! opts1%localoptions%finish -> initlocaloptions -> finalize_algorithm. That
! chain is covered END TO END only by a run of the binary. It matters here more
! than usual: before a0001ae, initlocaloptions overwrote <finish> with <solver>
! one line after the parser had delivered it, so <finish> was DEAD for the whole
! life of the feature -- and this test was GREEN throughout, because it handed
! finalize_algorithm a finish string directly and never asked who had put it
! there.
!
! The binary evidence for that chain lives with the run that produced it, in
! its run folder (not in this repository), as out_<case> (stdout, which names
! the solver each refinement ran) beside
! lsaudit_<case>.rank0.csv (one row per local search). For a0001ae and 3da5415
! that is 2026-09-12/t105: out_fin_sbplx, out_fin_none, out_fin_nofinish and
! their lsaudit_fin_*.rank0.csv. A change to the <finish> chain needs a fresh
! pair of those, not just this file staying green.
!
!   run_all_tests.sh, block 1c

! The module name is the one the `USE localsolver` inside finalize_algorithm asks
! for. Nothing of the real local solver is needed here: only the name it
! dispatches on, which is what this test is about.
MODULE localsolver
    USE iso_c_binding
    USE scattersearchtypes
    IMPLICIT NONE
    INTEGER, PARAMETER :: DPL = SELECTED_REAL_KIND(P=PRECISION_D, R=RANGE_D)
    ! What the stub saw, and whether it was reached at all.
    CHARACTER(LEN=20) :: ls_seen_solver = ''
    INTEGER :: ls_calls = 0
    ! The cost the stub pretends the refinement reached.
    REAL(KIND=DPL) :: ls_returns_f = 0.0_DPL
    ! The point it pretends to have reached it at.
    REAL(KIND=DPL) :: LS_MARK = 7.125_DPL
CONTAINS
    SUBROUTINE call_local_solver(problem1, exp1, opts1, fitnessfunction, x0, fval, NPROC, neval, centercriteria, &
                                    local_solver_vars)
        IMPLICIT NONE
        TYPE(local_solver_help_vars), INTENT(INOUT) :: local_solver_vars
        TYPE(problem), INTENT(INOUT) :: problem1
        TYPE(opts), INTENT(INOUT) :: opts1
        TYPE(C_PTR), INTENT(INOUT) :: exp1
        INTEGER, INTENT(INOUT) :: NPROC
        INTEGER, INTENT(IN) :: centercriteria
        INTEGER(C_LONG), INTENT(INOUT) :: neval
        REAL(KIND=DPL), INTENT(INOUT) :: fval
        TYPE(C_FUNPTR), INTENT(INOUT) :: fitnessfunction
        REAL(KIND=DPL), DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: x0

        ls_calls = ls_calls + 1
        ls_seen_solver = opts1%localoptions%solver
        x0 = LS_MARK
        fval = ls_returns_f
        neval = 7
    END SUBROUTINE call_local_solver
END MODULE localsolver

! ssm_evalfc as finalize_algorithm uses it: re-evaluate the point the local
! solver returned. The stub reports whatever the case under test needs.
MODULE evalstub
    USE iso_c_binding
    USE scattersearchtypes
    IMPLICIT NONE
    INTEGER, PARAMETER :: DPE = SELECTED_REAL_KIND(P=PRECISION_D, R=RANGE_D)
    REAL(KIND=DPE) :: eval_returns = 0.0_DPE
CONTAINS
    FUNCTION ssm_evalfc(exp1, fitnessfunction, x, problem1, opts1, nconst, idopenmp) RESULT(outt)
        IMPLICIT NONE
        TYPE(opts), INTENT(IN) :: opts1
        TYPE(problem), INTENT(IN) :: problem1
        TYPE(C_PTR), INTENT(INOUT) :: exp1
        TYPE(C_FUNPTR), INTENT(INOUT) :: fitnessfunction
        REAL(KIND=DPE), DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: x
        INTEGER, INTENT(IN) :: nconst, idopenmp
        TYPE(outfuction) :: outt
        outt%include = 1
        outt%pena = 0.0_DPE
        outt%value = eval_returns
        outt%value_penalty = eval_returns
        ALLOCATE(outt%x(SIZE(x)))
        outt%x = x
    END FUNCTION ssm_evalfc
END MODULE evalstub

! The shipped finalize_algorithm and initlocaloptions, verbatim.
MODULE finalize_host
    USE iso_c_binding
    USE scattersearchtypes
    USE common_functions
    USE evalstub
    IMPLICIT NONE
CONTAINS
#include "finalize_algorithm.inc"
END MODULE finalize_host

PROGRAM test_finish_xbest
    USE iso_c_binding
    USE scattersearchtypes
    USE localsolver
    USE evalstub
    USE finalize_host
    IMPLICIT NONE
    INTEGER, PARAMETER :: DP = SELECTED_REAL_KIND(P=PRECISION_D, R=RANGE_D)
    INTEGER, PARAMETER :: N = 4
    TYPE(outfuction) :: outfunct
    REAL(KIND=DP) :: X0(N), xbest(N)
    INTEGER :: i, failures, distinct

    failures = 0

    ! ---------------------------------------------------------------- case (1)
    ! a refined point and the cost it produced -- deliberately unrelated numbers,
    ! so a vector made of the cost cannot pass for the real one
    X0 = (/ 1.25_DP, -0.5_DP, 3.75_DP, -2.0_DP /)
    outfunct%value = 42.0_DP
    outfunct%value_penalty = 42.0_DP
    ALLOCATE(outfunct%x(N))
    outfunct%x = X0

    ! what the code used to do
    xbest = outfunct%value
    distinct = count_distinct(xbest, N)
    CALL check(distinct == 1, 'the cost broadcasts: dim copies of one number')
    CALL check(xbest(1) == 42.0_DP, 'and that number is the cost, not a coordinate')

    ! what it does now
    xbest = X0
    CALL check(count_distinct(xbest, N) == N, 'the point keeps its distinct components')
    DO i = 1, N
        IF (xbest(i) /= X0(i)) failures = failures + 1
    END DO
    CALL check(ALL(xbest == X0), 'and every component matches the refined point')

    ! %x carries the same point, so either source is defensible; X0 is used
    ! because it is in scope and owes nothing to what ssm_evalfc chose to fill in
    CALL check(ALL(outfunct%x == X0), 'ssm_evalfc reports the point it evaluated')

    ! ---------------------------------------------------------------- case (2)
    CALL case_finish_solver()
    CALL case_gate()
    CALL case_no_finish()
    CALL case_initlocaloptions()
    CALL case_n2_default()

    WRITE (*,*)
    IF (failures == 0) THEN
        WRITE (*,'(A)') 'PASSED (0 failures)'
    ELSE
        WRITE (*,'(A,I0,A)') 'FAILED (', failures, ' failures)'
        CALL EXIT(1)
    END IF

CONTAINS

    ! The solver the final refinement dispatches on must be <finish>, not the
    ! <solver> the run has been using (in shade, the last roulette pick).
    SUBROUTINE case_finish_solver()
        INTEGER :: fin
        REAL(KIND=DP), ALLOCATABLE :: xb(:), fb(:)
        fin = 2                                       ! out of time: a normal end
        CALL run_finalize(fin, 10.0_DP, 1.0_DP, xb, fb, .TRUE.)
        CALL check(ls_calls == 1, 'fin=2 (out of time): the final refinement runs')
        CALL check(TRIM(ls_seen_solver) == 'nlopt.SBPLX', &
                   'and it dispatches on <finish>, not on the solver of the run')
        CALL check(fb(1) == 1.0_DP, 'the improved cost is kept')
        CALL check(ALL(xb == LS_MARK), 'next to the point the refinement returned')
    END SUBROUTINE case_finish_solver

    ! fin == 3 is the value to reach: the run already has what it was asked for
    ! and MATLAB does not refine it. fin == 4 is a stop from outside.
    SUBROUTINE case_gate()
        INTEGER :: fin
        REAL(KIND=DP), ALLOCATABLE :: xb(:), fb(:)
        fin = 3
        CALL run_finalize(fin, 10.0_DP, 1.0_DP, xb, fb, .TRUE.)
        CALL check(ls_calls == 0, 'fin=3 (value to reach): no final refinement')
        fin = 4
        CALL run_finalize(fin, 10.0_DP, 1.0_DP, xb, fb, .TRUE.)
        CALL check(ls_calls == 0, 'fin=4 (stopped from outside): no final refinement')
        fin = 1
        CALL run_finalize(fin, 10.0_DP, 1.0_DP, xb, fb, .TRUE.)
        CALL check(ls_calls == 1, 'fin=1 (out of evaluations): the final refinement runs')
    END SUBROUTINE case_gate

    ! No <finish>: the run's own solver keeps doing the final polish, which is
    ! what every input that does not set <finish> has always got.
    SUBROUTINE case_no_finish()
        INTEGER :: fin
        REAL(KIND=DP), ALLOCATABLE :: xb(:), fb(:)
        fin = 2
        CALL run_finalize(fin, 10.0_DP, 1.0_DP, xb, fb, .FALSE.)
        CALL check(ls_calls == 1, 'no <finish>: the final refinement still runs')
        CALL check(TRIM(ls_seen_solver) == 'dhc', 'and it uses the solver of the run')
    END SUBROUTINE case_no_finish

    ! The root cause: initlocaloptions used to assign finish(1) = solver, on the
    ! one line every eSS variant runs between problem_specifications and its main
    ! loop, so <finish> never reached the final refinement at all.
    SUBROUTINE case_initlocaloptions()
        TYPE(opts) :: opts1
        opts1%localoptions%empty = 0
        opts1%localoptions%solver = 'dhc'
        opts1%localoptions%n1 = 1
        opts1%localoptions%n2 = 10
        ALLOCATE(opts1%localoptions%finish(1))
        opts1%localoptions%finish(1) = 'nlopt.SBPLX'
        CALL initlocaloptions(opts1)
        CALL check(TRIM(opts1%localoptions%finish(1)) == 'nlopt.SBPLX', &
                   'initlocaloptions leaves <finish> alone')
        CALL check(TRIM(opts1%localoptions%solver) == 'dhc', 'and leaves <solver> alone')
    END SUBROUTINE case_initlocaloptions

    ! <n1> default / <n2> default reach Fortran as -1 and nothing resolved them.
    ! n2 = -1 is then read as n_critical and the tail of ssm_local_filters turns
    ! "n2 <= 0" into localoptions%empty = 1, which disables every local search
    ! after the first one of the run: an input asking for the DEFAULT cadence
    ! got exactly one local search. initlocaloptions resolves both to the MATLAB
    ! defaults, n1 = 1 and n2 = 10.
    SUBROUTINE case_n2_default()
        TYPE(opts) :: opts1
        opts1%localoptions%empty = 0
        opts1%localoptions%solver = 'dhc'
        opts1%localoptions%n1 = -1
        opts1%localoptions%n2 = -1
        CALL initlocaloptions(opts1)
        CALL check(opts1%localoptions%n2 == 10, '<n2> default resolves to 10, not -1')
        CALL check(opts1%localoptions%n1 == 1,  '<n1> default resolves to 1, not -1')
        ! The rule this exists for: with n2 > 0 the local search is never
        ! switched off behind the input's back.
        CALL check(.NOT. (opts1%localoptions%n2 <= 0), &
                   'and n2 > 0, so the "n2 <= 0 => empty = 1" rule cannot fire')
        CALL check(opts1%localoptions%empty == 0, 'the local search stays enabled')

        ! A cadence the input DID set is not touched.
        opts1%localoptions%n1 = 3
        opts1%localoptions%n2 = 7
        CALL initlocaloptions(opts1)
        CALL check(opts1%localoptions%n1 == 3 .AND. opts1%localoptions%n2 == 7, &
                   'an explicit <n1>/<n2> survives unchanged')
    END SUBROUTINE case_n2_default

    ! One call of the real finalize_algorithm on a minimal but complete state.
    SUBROUTINE run_finalize(fin, f_start, f_refined, xb, fb, with_finish)
        INTEGER, INTENT(INOUT) :: fin
        REAL(KIND=DP), INTENT(IN) :: f_start, f_refined
        REAL(KIND=DP), DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: xb, fb
        LOGICAL, INTENT(IN) :: with_finish
        TYPE(C_PTR) :: exp1
        TYPE(C_FUNPTR) :: fitnessfunction
        TYPE(resultsf) :: results
        TYPE(opts) :: opts1
        TYPE(Refsettype) :: refset
        TYPE(problem) :: problem1
        TYPE(local_solver_help_vars) :: lsv
        INTEGER(C_LONG) :: nfuneval
        INTEGER(C_INT) :: cfin, NPROC, nconst, nvar, idp
        REAL(KIND=DP) :: cputime3

        ls_calls = 0
        ls_seen_solver = ''
        ls_returns_f = f_refined
        eval_returns = f_refined

        exp1 = C_NULL_PTR
        fitnessfunction = C_NULL_FUNPTR

        opts1%localoptions%empty = 0
        opts1%localoptions%solver = 'dhc'          ! what the run has been using
        IF (with_finish) THEN
            ALLOCATE(opts1%localoptions%finish(1))
            opts1%localoptions%finish(1) = 'nlopt.SBPLX'
        END IF
        opts1%useroptions%iterprint = 0
        opts1%useroptions%tolc = 1.0e-6_DP

        ALLOCATE(problem1%vtr(1))
        problem1%vtr(1) = -1.0e30_DP
        problem1%ineq = 0

        IF (ALLOCATED(xb)) DEALLOCATE(xb)
        IF (ALLOCATED(fb)) DEALLOCATE(fb)
        ALLOCATE(xb(1)); xb = 0.0_DP
        ALLOCATE(fb(1)); fb = f_start

        ALLOCATE(results%f(0))
        ALLOCATE(results%x(1, 0))
        ALLOCATE(results%time(0))
        ALLOCATE(results%neval(0))
        ALLOCATE(refset%x(1, 1));    refset%x = 0.0_DP
        ALLOCATE(refset%f(1));       refset%f = f_start
        ALLOCATE(refset%fpen(1));    refset%fpen = f_start
        ALLOCATE(refset%penalty(1)); refset%penalty = 0.0_DP
        ALLOCATE(results%refsett%x(1, 1))
        ALLOCATE(results%refsett%f(1))
        ALLOCATE(results%refsett%fpen(1))
        ALLOCATE(results%refsett%penalty(1))

        nfuneval = 0
        cfin = fin
        NPROC = 1
        nconst = 0
        nvar = 1
        idp = 0
        cputime3 = 1.0_DP

        CALL finalize_algorithm(exp1, problem1, results, opts1, fitnessfunction, refset, xb, fb, &
                                cfin, nfuneval, NPROC, cputime3, nconst, nvar, lsv, idp)
        fin = cfin
    END SUBROUTINE run_finalize

    INTEGER FUNCTION count_distinct(v, n_)
        REAL(KIND=DP), INTENT(IN) :: v(:)
        INTEGER, INTENT(IN) :: n_
        INTEGER :: a, b
        LOGICAL :: seen
        count_distinct = 0
        DO a = 1, n_
            seen = .FALSE.
            DO b = 1, a - 1
                IF (v(b) == v(a)) seen = .TRUE.
            END DO
            IF (.NOT. seen) count_distinct = count_distinct + 1
        END DO
    END FUNCTION count_distinct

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

END PROGRAM test_finish_xbest
