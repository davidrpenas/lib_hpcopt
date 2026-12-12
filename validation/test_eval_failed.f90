! ONE definition of "this evaluation produced no usable cost", and the two
! places that decide a run on it.
!
! There used to be three definitions and they disagreed about DBL_MAX:
!
!   ssm_evalfc        value1 .NE. value1 .OR. ABS(value1) .GE. INF   -> DBL_MAX OK
!   shade / coshade   ... .OR. value1 .EQ. DBL_MAX                   -> DBL_MAX failed
!
! and DBL_MAX is exactly what the PEtab seam returns for a point AMICI cannot
! integrate (PEtab_PL_v4_0_0_..._cost_function.cpp: `*fx = DBL_MAX;` on
! "Encountered sigma <= 0 in sigmay!") and what the AMIGO layer returns for a
! failed ODE solve. Through ssm_evalfc such a point entered the reference set
! with a cost of 1.8e308, could seed a local search from there, and was never
! counted in EVALUATION FAILED.
!
! What this file pins:
!
!   1. evaluation_failed itself -- the truth table, INCLUDING the case that must
!      NOT be a failure. 1e300 is a perfectly ordinary cost for a badly scaled
!      least-squares objective and a predicate that rejected it would throw away
!      real work. The boundary is CLOSED at the sentinel: DBL_MAX itself fails.
!
!   2. The real ssm_evalfc, through the real C entry point (stubbed in
!      test_nlc_stubs.c), for every one of those cases. This is the site that
!      increments EVALUATION FAILED.
!
!   3. The real check_stopping_criteria, extracted VERBATIM from
!      scattersearchfunctions.f90 by run_all_tests.sh -- a copy would stay green
!      while the shipped one rotted. A run whose every evaluation failed has an
!      empty reference set, and the incumbent read out of it was 0.0; 0.0 is
!      below every positive <vtr>, so the run stopped on its first iteration and
!      announced the target reached. B2 with AMIGO_MAXSTEPS=50 did exactly that:
!      "EVALUATION FAILED : 630", "fbest: 0.0", "TOTAL TIME TO REACH VTR:
!      0.178316", exit 0.
!
! WHAT THIS FILE CANNOT SEE: the exit code and the closing banner of such a run.
! Those are C (printresults_end, main_file.c) and only a real run shows them.
!
!   gcc -c test_nlc_stubs.c
!   gfortran -std=legacy -cpp -o t scattersearchtypes.f90 common_functions.f90 \
!            funcevalinterface.f90 test_eval_failed.f90 test_nlc_stubs.o && ./t
!
!   run_all_tests.sh, block 1c
PROGRAM test_eval_failed
    USE iso_c_binding
    USE scattersearchtypes
    USE common_functions
    USE funcevalinterface
    IMPLICIT NONE
    INTEGER, PARAMETER :: DP = SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)
    INTEGER, PARAMETER :: NVAR = 4
    ! Must match the enum in test_nlc_stubs.c.
    INTEGER, PARAMETER :: STUB_FINITE = 0, STUB_NAN = 1, STUB_PINF = 2, &
                          STUB_MINF = 3, STUB_DBLMAX = 4, STUB_BIG = 5
    REAL(KIND=DP), DIMENSION(:), ALLOCATABLE :: x
    TYPE(problem) :: problem1
    TYPE(opts) :: opts1
    TYPE(outfuction) :: outt
    TYPE(C_PTR) :: exp1
    TYPE(C_FUNPTR) :: fitnessfunction
    REAL(KIND=DP) :: DBLMAX, PINF, MINF, QNAN
    INTEGER :: failures, unlatched

    failures = 0
    exp1 = C_NULL_PTR
    fitnessfunction = C_NULL_FUNPTR

    DBLMAX = HUGE(DBLMAX)
    ! Built in C, not written as Fortran literals: gfortran rejects an
    ! overflowing literal outright and folds 1.0d0/0.0d0 at compile time.
    ! setinfinity/setnan are the same entry points the shipped code uses.
    CALL stub_specials(PINF, MINF, QNAN)

    ! ---------------------------------------------------------------- 1
    CALL check(evaluation_failed(QNAN),        'NaN is a failed evaluation')
    CALL check(evaluation_failed(PINF),        '+infinity is a failed evaluation')
    CALL check(evaluation_failed(MINF),        '-infinity is a failed evaluation')
    CALL check(evaluation_failed(DBLMAX),      'DBL_MAX is a failed evaluation')
    CALL check(evaluation_failed(-DBLMAX),     '-DBL_MAX is a failed evaluation')
    CALL check(.NOT. evaluation_failed(1.0d300), '1e300 is NOT a failed evaluation')
    CALL check(.NOT. evaluation_failed(0.0d0),   'zero is NOT a failed evaluation')
    CALL check(.NOT. evaluation_failed(-1.0d300),'-1e300 is NOT a failed evaluation')

    ! ---------------------------------------------------------------- 2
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

    ! Everything from here to case 4 runs with the budget guard neither
    ! latched nor skipping, which is the ordinary case.
    unlatched = 0
    CALL stub_set_skipped(unlatched)
    CALL stub_set_latched(unlatched)
    CALL stub_reset_failevals()

    CALL check(include_for(STUB_FINITE) == 1, 'ssm_evalfc: a finite cost is included')
    CALL check(include_for(STUB_NAN)    == 0, 'ssm_evalfc: a NaN cost is not included')
    CALL check(include_for(STUB_PINF)   == 0, 'ssm_evalfc: +infinity is not included')
    CALL check(include_for(STUB_MINF)   == 0, 'ssm_evalfc: -infinity is not included')
    CALL check(include_for(STUB_DBLMAX) == 0, 'ssm_evalfc: DBL_MAX is not included')
    CALL check(include_for(STUB_BIG)    == 1, 'ssm_evalfc: 1e300 IS included')

    ! ---------------------------------------------------------------- 3
    CALL check_vtr()

    ! ---------------------------------------------------------------- 4
    CALL check_skipped()

    ! ---------------------------------------------------------------- 5
    CALL check_latched_stop()

    ! ---------------------------------------------------------------- 6
    CALL check_abort_decision()

    ! ---------------------------------------------------------------- 7
    CALL check_cooperative_stop()

    WRITE (*,*)
    IF (failures == 0) THEN
        WRITE (*,'(A)') 'PASSED (0 failures)'
    ELSE
        WRITE (*,'(A,I0,A)') 'FAILED (', failures, ' failures)'
        CALL EXIT(1)
    END IF

CONTAINS

    ! The real stopping criteria, extracted verbatim by run_all_tests.sh.
#include "check_stopping_criteria.inc"

    SUBROUTINE check_vtr()
        TYPE(problem) :: p
        TYPE(opts) :: o
        REAL(KIND=DP), DIMENSION(:), ALLOCATABLE :: fb
        INTEGER(C_LONG) :: nfuneval
        INTEGER :: fin

        o%useroptions%maxeval = 1000000
        o%useroptions%maxtime = 1.0d6
        ALLOCATE(p%vtr(1))
        p%vtr(1) = REAL(384.0d0, KIND=DP)
        ALLOCATE(fb(1))
        nfuneval = 0

        ! The incumbent a real evaluation produced, below the target.
        fb(1) = REAL(100.0d0, KIND=DP)
        fin = check_stopping_criteria(p, o, REAL(0.0d0, KIND=C_DOUBLE), 0, fb, nfuneval)
        CALL check(fin == 3, 'VTR: a real cost below the target stops the run')

        ! The incumbent an empty reference set produced. This is the whole bug:
        ! 0.0 .LE. 384 and the run announced the target reached having evaluated
        ! nothing. It is still not a failure, so it still stops -- which is why
        ! the guards on refset%fpen(1) have to leave fbest at INFINITE.
        fb(1) = REAL(0.0d0, KIND=DP)
        fin = check_stopping_criteria(p, o, REAL(0.0d0, KIND=C_DOUBLE), 0, fb, nfuneval)
        CALL check(fin == 3, 'VTR: 0.0 is a cost like any other and does stop')

        ! What the incumbent must be when nothing was evaluated: INFINITE, i.e.
        ! DBL_MAX, which initbestvars sets and nothing overwrites.
        fb(1) = INFINITE
        fin = check_stopping_criteria(p, o, REAL(0.0d0, KIND=C_DOUBLE), 0, fb, nfuneval)
        CALL check(fin == 0, 'VTR: an unevaluated incumbent reaches no target')

        ! And the case a cosmetic `fbest < HUGE` guard would miss: a target so
        ! large that DBL_MAX satisfies it. The predicate is about the
        ! INCUMBENT, not about the comparison.
        p%vtr(1) = HUGE(p%vtr(1))
        fb(1) = INFINITE
        fin = check_stopping_criteria(p, o, REAL(0.0d0, KIND=C_DOUBLE), 0, fb, nfuneval)
        CALL check(fin == 0, 'VTR: a 1.8e308 target does not rescue an unevaluated run')

        fb(1) = QNAN
        p%vtr(1) = REAL(384.0d0, KIND=DP)
        fin = check_stopping_criteria(p, o, REAL(0.0d0, KIND=C_DOUBLE), 0, fb, nfuneval)
        CALL check(fin == 0, 'VTR: a NaN incumbent reaches no target')

        DEALLOCATE(fb)
        DEALLOCATE(p%vtr)
    END SUBROUTINE check_vtr

    ! A POINT THE BUDGET GUARD REFUSED IS NOT A FAILED EVALUATION.
    !
    ! It is not an evaluation at all: no objective ran, nothing was computed.
    ! The guard reports it with the same DBL_MAX a model that cannot be
    ! evaluated reports -- deliberately, so neither can become the answer -- so
    ! ssm_evalfc cannot tell them apart by the value and asks the guard instead.
    ! Counted as a failure, which is where it used to go, it swamped the column:
    ! PEtab v4.0.0 at maxtime 120 reported 112,648 evaluations and 110,335
    ! failures for ~2,313 real evaluations, and a finite <maxevaluation> was
    ! spent at ~40,000 refusals a second by points nobody evaluated.
    !
    ! outt%skipped is what the callers test before `nfuneval = nfuneval + 1`
    ! (eleven sites in scattersearchfunctions.f90 and
    ! parallelscattersearchfunctions.f90), so pinning it here pins TOTAL
    ! EVALUATIONS too.
    SUBROUTINE check_skipped()
        INTEGER :: zero, one
        INTEGER(C_LONG) :: stub_failevals

        zero = 0
        one  = 1

        ! The control: the guard did NOT skip, the model reported DBL_MAX. That
        ! is a failed evaluation and it is counted.
        CALL stub_set_skipped(zero)
        CALL stub_reset_failevals()
        CALL check(include_for(STUB_DBLMAX) == 0, &
            'ssm_evalfc: a DBL_MAX the model reported is not included')
        CALL check(outt%skipped == 0, &
            'ssm_evalfc: and it is not marked as skipped')
        CALL check(INT(stub_failevals()) == 1, &
            'ssm_evalfc: and it IS counted in EVALUATION FAILED')

        ! The skip: same value, guard marked. Out of the reference set all the
        ! same -- there is no cost to put there -- but not a failure.
        CALL stub_set_skipped(one)
        CALL stub_reset_failevals()
        CALL check(include_for(STUB_DBLMAX) == 0, &
            'ssm_evalfc: a point the guard skipped is not included either')
        CALL check(outt%skipped == 1, &
            'ssm_evalfc: and it is marked as skipped, so nfuneval skips it')
        CALL check(INT(stub_failevals()) == 0, &
            'ssm_evalfc: and it is NOT counted in EVALUATION FAILED')

        ! The marking decides, not the value: whatever the skipped call
        ! returned, it was not an evaluation.
        CALL stub_set_skipped(one)
        CALL stub_reset_failevals()
        CALL check(include_for(STUB_FINITE) == 0, &
            'ssm_evalfc: a skipped call is not included whatever it returned')
        CALL check(INT(stub_failevals()) == 0, &
            'ssm_evalfc: and still counts as no failure')

        CALL stub_set_skipped(zero)
        CALL stub_reset_failevals()
        CALL check(include_for(STUB_FINITE) == 1, &
            'ssm_evalfc: an ordinary evaluation is still included')
        CALL check(outt%skipped == 0, &
            'ssm_evalfc: and still counts as an evaluation')
    END SUBROUTINE check_skipped

    ! WHICH BUDGET RAN OUT. Once the guard has latched the run is over, and the
    ! only question left is which criterion to report. check_stopping_criteria
    ! tests `nfuneval >= maxeval` before `cputime >= maxtime`, and a latched
    ! guard answers every evaluation instantly, so a finite <maxevaluation> was
    ! spent inside the reserve window and a run stopped by the TIME guard
    ! reported fin = 1, "maximum number of evaluations". The guard is the only
    ! thing that knows.
    SUBROUTINE check_latched_stop()
        TYPE(problem) :: p
        TYPE(opts) :: o
        REAL(KIND=DP), DIMENSION(:), ALLOCATABLE :: fb
        INTEGER(C_LONG) :: nfuneval
        INTEGER :: fin, zero, evals, time1

        zero  = 0
        evals = 1
        time1 = 2

        o%useroptions%maxeval = 1000
        o%useroptions%maxtime = 1.0d6
        ALLOCATE(fb(1))
        fb(1) = REAL(100.0d0, KIND=DP)
        ! The evaluation budget looks spent -- which on a latched run it is,
        ! by refusals rather than by evaluations.
        nfuneval = 5000

        CALL stub_set_latched(time1)
        fin = check_stopping_criteria(p, o, REAL(0.0d0, KIND=C_DOUBLE), 0, fb, nfuneval)
        CALL check(fin == 2, &
            'stop: a TIME-latched guard reports the time stop, not the eval one')

        CALL stub_set_latched(evals)
        fin = check_stopping_criteria(p, o, REAL(0.0d0, KIND=C_DOUBLE), 0, fb, nfuneval)
        CALL check(fin == 1, &
            'stop: an EVALUATION-latched guard reports the evaluation stop')

        CALL stub_set_latched(zero)
        nfuneval = 0
        fin = check_stopping_criteria(p, o, REAL(0.0d0, KIND=C_DOUBLE), 0, fb, nfuneval)
        CALL check(fin == 0, &
            'stop: an unlatched guard decides nothing on its own')

        DEALLOCATE(fb)
    END SUBROUTINE check_latched_stop

    ! WHEN "THERE IS NOTHING TO OPTIMISE" IS THE TRUTH, AND WHEN IT IS A LIE.
    !
    ! An empty reference set used to end the whole job. Two places build one:
    ! create_refset (scattersearchfunctions.f90) and adaptation_configuration
    ! (parallelscattersearchfunctions.f90), and they had already drifted --
    ! create_refset had learnt that a latched budget guard explains an empty
    ! set and adaptation_configuration had not, so a latched slave aborted the
    ! job the other site had just decided to keep alive. They now ask ONE
    ! function, which is what this exercises.
    !
    ! Two innocent explanations, either of which is enough:
    !
    !   the guard latched   the budget ran out. Every evaluation from then on
    !                       is refused BY DESIGN and reported with the same
    !                       non-evaluable sentinel a broken model reports.
    !   an evaluable        cess rebuilds a reference set on every restart. A
    !   incumbent           restart whose fresh population all fails is not a
    !                       run that computed nothing: it is a run holding the
    !                       best point anybody found, and exit 48 would throw
    !                       it away while announcing that every evaluation of
    !                       the run had failed.
    !
    ! Only with BOTH absent is exit 48 the truth. That case is real and must
    ! keep working: AMIGO B2 with AMIGO_MAXSTEPS=50 fails to integrate at every
    ! sampled point, no budget has run out, and nothing was ever computed.
    SUBROUTINE check_abort_decision()
        INTEGER :: zero, evals, time1

        zero  = 0
        evals = 1
        time1 = 2

        ! No latch, no incumbent -- the B2 case, and the only one that aborts.
        CALL stub_set_latched(zero)
        CALL check(run_has_no_evaluable_point(INFINITE), &
            'abort: no latch and no incumbent is a run that computed nothing')
        CALL check(run_has_no_evaluable_point(QNAN), &
            'abort: a NaN incumbent is no incumbent either')

        ! Latched: the budget ran out, which is not the same statement.
        CALL stub_set_latched(time1)
        CALL check(.NOT. run_has_no_evaluable_point(INFINITE), &
            'abort: a TIME-latched guard is not a run that computed nothing')
        CALL stub_set_latched(evals)
        CALL check(.NOT. run_has_no_evaluable_point(INFINITE), &
            'abort: nor is an EVALUATION-latched one')

        ! No latch, but the run is holding an answer -- the cess restart.
        CALL stub_set_latched(zero)
        CALL check(.NOT. run_has_no_evaluable_point(REAL(1154.2d0, KIND=DP)), &
            'abort: an evaluable incumbent is not thrown away')
        CALL check(.NOT. run_has_no_evaluable_point(REAL(0.0d0, KIND=DP)), &
            'abort: 0.0 is a cost like any other and counts as an incumbent')
        CALL check(.NOT. run_has_no_evaluable_point(REAL(1.0d300, KIND=DP)), &
            'abort: and so is 1e300, which is not the sentinel')

        ! Both at once.
        CALL stub_set_latched(time1)
        CALL check(.NOT. run_has_no_evaluable_point(REAL(1154.2d0, KIND=DP)), &
            'abort: latched AND holding an answer is certainly not one')

        CALL stub_set_latched(zero)
    END SUBROUTINE check_abort_decision

    ! THE SAME ANSWER ON THE COOPERATIVE PATH.
    !
    ! check_stopping_criteria asks the guard; the MPI methods never did. They
    ! stop through stoppingcriteriamodule -> asynchronousstoppingcriteriaess
    ! (saCeSS, coshade, saCDE, hyper) or call the latter directly (aCeSS_dist,
    ! eSSm), and none of those sites had learnt about the latch. A latched
    ! guard REFUSES every evaluation and the refusals are counted apart from
    ! nfuneval, so `nfuneval >= maxeval` can never become true afterwards: an
    ! evaluation-bounded saCeSS run froze at NFunEvals 29 999 and was still
    ! turning at iteration 233 434 when it was killed by hand.
    !
    ! budget_latched_stop is the ONE predicate both sides now ask. What this
    ! pins is that it answers with the fin code of the criterion the guard
    ! actually hit, and that it agrees with check_stopping_criteria on every
    ! latch reason -- a second opinion is how the two drifted apart the first
    ! time (create_refset against adaptation_configuration, section 6).
    SUBROUTINE check_cooperative_stop()
        TYPE(problem) :: p
        TYPE(opts) :: o
        REAL(KIND=DP), DIMENSION(:), ALLOCATABLE :: fb
        INTEGER(C_LONG) :: nfuneval
        INTEGER :: reason, fin, zero, evals, time1

        zero  = 0
        evals = 1
        time1 = 2

        o%useroptions%maxeval = 1000
        o%useroptions%maxtime = 1.0d6
        ALLOCATE(fb(1))
        fb(1) = REAL(100.0d0, KIND=DP)
        ! Frozen one short of the budget, which is what a latched run looks
        ! like from the outside: the refusals are not in this counter.
        nfuneval = 999

        ! No latch: the predicate must not invent a stop, and must not leave
        ! a stale code behind in reason either -- a caller that copies reason
        ! without looking at the result would end the run on nothing.
        CALL stub_set_latched(zero)
        reason = 7
        CALL check(.NOT. budget_latched_stop(reason), &
            'coop: an unlatched guard is not a stop')
        CALL check(reason == 0, &
            'coop: and it reports no criterion at all')

        ! The EVALUATION latch -> fin 1, the evaluation banner.
        CALL stub_set_latched(evals)
        reason = 0
        CALL check(budget_latched_stop(reason), &
            'coop: an EVALUATION-latched guard is a stop')
        CALL check(reason == 1, &
            'coop: reported as fin 1, the maximum-evaluations criterion')
        fin = check_stopping_criteria(p, o, REAL(0.0d0, KIND=C_DOUBLE), 0, fb, nfuneval)
        CALL check(fin == reason, &
            'coop: and check_stopping_criteria says exactly the same')

        ! The TIME latch -> fin 2, the time banner. The distinction is the
        ! whole reason the guard is asked at all: refusals come back at
        ! ~40,000 a second, so a run that ran out of TIME spends the rest of
        ! a finite <maxevaluation> inside the reserve window and would be
        ! announced as the evaluation stop by any test that counted instead.
        CALL stub_set_latched(time1)
        reason = 0
        CALL check(budget_latched_stop(reason), &
            'coop: a TIME-latched guard is a stop')
        CALL check(reason == 2, &
            'coop: reported as fin 2, the maximum-time criterion')
        fin = check_stopping_criteria(p, o, REAL(0.0d0, KIND=C_DOUBLE), 0, fb, nfuneval)
        CALL check(fin == reason, &
            'coop: and check_stopping_criteria agrees on that one too')

        ! The assertion that used to stand here, `reason .NE. 3`, was vacuous:
        ! four lines above it the test has already checked `reason == 2`, so
        ! nothing could make it fail. What it was trying to say -- that a run
        ! the budget guard ended reports one of the two budget criteria and
        ! never the cooperating-process stop (3) or the user stop (4) -- is
        ! already said, and said non-vacuously, by the two `reason == 1` and
        ! `reason == 2` checks and by the two `fin == reason` checks beside
        ! them. An assertion that cannot fail is worse than no assertion: it
        ! reads as coverage.

        CALL stub_set_latched(zero)
        DEALLOCATE(fb)
    END SUBROUTINE check_cooperative_stop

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

END PROGRAM test_eval_failed
