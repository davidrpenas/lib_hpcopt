! S7: where the local search starts, and which row its result replaces.
!
! eLSHADE+ (elshade_local_filters.m:4-45, 129-147) ranks the **Refset** -- the
! population -- picks the start point from it, and writes the local solution
! back into Refset(I,:). The Fortran ranked the **childset**: the trial vectors
! of the generation that had just been through selection, most of which had
! already lost to their parents. So the local solver was handed a rejected child
! and its result went back through childset%parent_index.
!
! ssm_local_filters now takes an optional `from_refset`. Absent (every eSS
! variant) nothing changes: the childset the caller passes is ranked, and the
! result goes back through parent_index. Set (shade), the population is ranked
! and I(1) IS the refset row.
!
! Each case runs its fixture through the routine TWICE. The first call is
! stage 1, the minloc over startset; on its way out ssm_local_filters sets
! stage_1 = 0 and stage_2 = 1, so the second call takes the balance-ranking
! branch -- a different piece of code, which read the childset just as wrongly,
! and which a test that stopped after one call could not see. (Task 10.5
! review.)
!
! The subroutine is extracted VERBATIM from localsolver.f90 by run_all_tests.sh,
! together with the three helpers it calls there: its module chain (dhc_mod,
! misqp_interface, the MPI C side) cannot be linked into a unit test, and a copy
! of the routine would stay green while the shipped one rotted. call_local_solver
! is stubbed and records the point it was handed.
!
! THE BUDGET LEFT (case_budget_cap, case_budget_filters), saCeSS and COSHADE
! only. Their <maxevaluation> is the run's total and a local search is never cut
! by it, so while ls_budget.c's count exchange is armed ssm_local_filters hands a
! search this rank's share of what is left, ceil((E - view) / W), instead of its
! whole <evalmax> whenever the share is the smaller (from the first search when
! E / W is below <evalmax>), restores <evalmax> after it, and skips the search
! when the share is below its solver's floor. The rule is
! ls_budget_search_cap (common_functions.f90), pinned on its own first; then the
! real routine is run with the exchange off -- every other method, every
! sequential run: nothing is asked and nothing changes, whatever the budget --
! and armed, with the view and W the stubs in test_nlc_stubs.c report; the stub
! records the cap it was handed.
!
!   run_all_tests.sh, block 1c

MODULE lsstub
    USE iso_c_binding
    USE scattersearchtypes
    IMPLICIT NONE
    INTEGER, PARAMETER :: DPS = SELECTED_REAL_KIND(P=PRECISION_D, R=RANGE_D)
    ! The point the stub was handed, and the point it pretends to have reached.
    REAL(KIND=DPS), DIMENSION(:), ALLOCATABLE :: ls_x0_seen
    REAL(KIND=DPS), PARAMETER :: LS_MARK = -33.5_DPS
    INTEGER :: ls_calls = 0
    ! Every point the stub was handed, in call order. The fixture goes through
    ! two calls now, and the first start point still has to be readable after
    ! the second one has overwritten ls_x0_seen.
    REAL(KIND=DPS), DIMENSION(:,:), ALLOCATABLE :: ls_x0_hist
    ! The evaluation cap (evals_per_iter) the last search was handed.
    INTEGER :: ls_cap_seen = -1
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
        REAL(KIND=DPS), INTENT(INOUT) :: fval
        TYPE(C_FUNPTR), INTENT(INOUT) :: fitnessfunction
        REAL(KIND=DPS), DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: x0

        ls_calls = ls_calls + 1
        ls_cap_seen = local_solver_vars%evals_per_iter
        IF (ALLOCATED(ls_x0_seen)) DEALLOCATE(ls_x0_seen)
        ALLOCATE(ls_x0_seen(SIZE(x0)))
        ls_x0_seen = x0
        CALL push_x0(x0)
        ! A solution that shares no coordinate with any start point, so that the
        ! row it lands in is unambiguous.
        x0 = LS_MARK
        fval = 0.0_DPS
        neval = neval + 3
    END SUBROUTINE call_local_solver

    SUBROUTINE push_x0(x0)
        IMPLICIT NONE
        REAL(KIND=DPS), DIMENSION(:), INTENT(IN) :: x0
        REAL(KIND=DPS), DIMENSION(:,:), ALLOCATABLE :: bigger
        INTEGER :: n

        IF (.NOT. ALLOCATED(ls_x0_hist)) THEN
            ALLOCATE(ls_x0_hist(SIZE(x0), 1))
            ls_x0_hist(:, 1) = x0
        ELSE
            n = SIZE(ls_x0_hist, 2)
            ALLOCATE(bigger(SIZE(x0), n + 1))
            bigger(:, 1:n) = ls_x0_hist
            bigger(:, n + 1) = x0
            CALL MOVE_ALLOC(bigger, ls_x0_hist)
        END IF
    END SUBROUTINE push_x0

    ! ssm_local_filters asks for misqp's floor through these two. The real ones
    ! live in localsolver.f90's own module and in misqp_interface, whose chain
    ! cannot be linked here; the misqp floor itself is pinned by
    ! test_misqp_eval_cap.f90. Same rule: not positive is no cap, otherwise at
    ! least 3*(ncont+1).
    FUNCTION misqp_effective_eval_cap(evals_per_iter, ncont) RESULT(cap)
        IMPLICIT NONE
        INTEGER, INTENT(IN) :: evals_per_iter, ncont
        INTEGER :: cap
        cap = evals_per_iter
        IF (cap .LE. 0) THEN
            cap = 0
            RETURN
        END IF
        IF (3*(ncont + 1) .GT. cap) cap = 3*(ncont + 1)
    END FUNCTION misqp_effective_eval_cap

    FUNCTION misqp_continuous_count(n, int_var, bin_var) RESULT(ncont)
        IMPLICIT NONE
        INTEGER, INTENT(IN) :: n, int_var, bin_var
        INTEGER :: ncont
        ncont = n - int_var - bin_var
    END FUNCTION misqp_continuous_count
END MODULE lsstub

! The shipped ssm_local_filters and the three helpers it calls, verbatim.
MODULE lsfilters_host
    USE iso_c_binding
    USE scattersearchtypes
    USE common_functions
    USE qsort_module
    USE funcevalinterface
    USE lsstub
    IMPLICIT NONE
CONTAINS
#include "ssm_local_filters.inc"
END MODULE lsfilters_host

PROGRAM test_shade_ls_point
    USE iso_c_binding
    USE scattersearchtypes
    USE common_functions
    USE lsstub
    USE lsfilters_host
    IMPLICIT NONE
    INTEGER, PARAMETER :: DP = SELECTED_REAL_KIND(P=PRECISION_D, R=RANGE_D)
    INTEGER, PARAMETER :: NV = 2, NP = 3
    INTEGER :: failures
    ! test_nlc_stubs.c: what the budget stubs report and what they were told.
    INTEGER(C_LONG), EXTERNAL :: stub_ls_capped, stub_ls_skipped, stub_views_asked
    ! A budget no fixture reaches.
    INTEGER(C_LONG_LONG), PARAMETER :: NO_REACH = 1000000000000_C_LONG_LONG

    failures = 0

    CALL case_children()
    CALL case_population()
    CALL case_threshold()
    CALL case_budget_cap()
    CALL case_budget_filters()

    WRITE (*,*)
    IF (failures == 0) THEN
        WRITE (*,'(A)') 'PASSED (0 failures)'
    ELSE
        WRITE (*,'(A,I0,A)') 'FAILED (', failures, ' failures)'
        CALL EXIT(1)
    END IF

CONTAINS

    ! No from_refset: what every eSS variant does and must keep doing. The best
    ! CHILD is the start point and the local solution replaces its parent.
    SUBROUTINE case_children()
        TYPE(Refsettype) :: refset, childset
        REAL(KIND=DP), DIMENSION(:), ALLOCATABLE :: xbest, fbest
        INTEGER :: stage1_mid, stage2_mid
        CALL run_filters(refset, childset, xbest, fbest, .FALSE., .FALSE., stage1_mid, stage2_mid)
        CALL check(ls_calls == 2, 'children: both local searches ran')
        CALL check(ALL(ls_x0_hist(:,1) == 10.0_DP), &
                   'children: the start point is the best child, not a member of the population')
        ! childset%parent_index(1) = 3
        CALL check(ALL(refset%x(:,3) == LS_MARK), &
                   'children: the local solution replaces the parent the child came from')
        CALL check(refset%fpen(3) == 0.0_DP, 'children: and that parent keeps the new cost')
        ! Stage 2, on the second call: the eSS variants must keep ranking the
        ! childset there too. With balance = 1 the ranking is the distance to
        ! the points already tried, and child 3 is the farthest of the three.
        CALL check(stage1_mid == 0 .AND. stage2_mid == 1, &
                   'children: the first call left the routine in stage 2')
        CALL check(ALL(ls_x0_hist(:,2) == 30.0_DP), &
                   'children, stage 2: the start point is the child farthest from what was already tried')
    END SUBROUTINE case_children

    ! from_refset: the population is ranked and I(1) IS the refset row. The
    ! childset the caller passes is not consulted at all -- which is the point,
    ! and why it is still passed here holding values nothing else could produce.
    SUBROUTINE case_population()
        TYPE(Refsettype) :: refset, childset
        REAL(KIND=DP), DIMENSION(:), ALLOCATABLE :: xbest, fbest
        INTEGER :: stage1_mid, stage2_mid
        CALL run_filters(refset, childset, xbest, fbest, .TRUE., .TRUE., stage1_mid, stage2_mid)
        CALL check(ls_calls == 2, 'population: both local searches ran')
        CALL check(ALL(ls_x0_hist(:,1) == 1.0_DP), &
                   'population: the start point is the best member of the population')
        CALL check(ALL(refset%x(:,1) == LS_MARK), &
                   'population: the local solution replaces the member it started from')
        CALL check(refset%fpen(1) == 0.0_DP, 'population: and that member keeps the new cost')
        ! The population has no parent_index. Reading the refset row through one
        ! is what left shade with nowhere to put the local solution.
        CALL check(.NOT. ALLOCATED(refset%parent_index), &
                   'population: and it got there without a parent_index')
        ! The half the Task 10.5 review asked for. Stage 1 is a minloc; stage 2
        ! is the balance ranking, an entirely separate block that also reads
        ! startset, and that also used to read the childset. A repair of stage 1
        ! alone would have left every local search after the first one starting
        ! from a rejected child.
        !
        ! With balance = 1 the score is the distance to the points already
        ! tried: member 1 IS the local solution of the first call (distance 0),
        ! member 2 sits next to its start point, and member 3 is the farthest --
        ! so the start point is refset column 3, x = 3.0. Every child is 10, 20
        ! or 30, so a start point taken from the childset could not be mistaken
        ! for this one.
        CALL check(stage1_mid == 0 .AND. stage2_mid == 1, &
                   'population: the first call left the routine in stage 2')
        CALL check(ALL(ls_x0_hist(:,2) == 3.0_DP), &
                   'population, stage 2: the start point is the member farthest from what was already tried')
        ! Every column of either set holds one repeated value, so the first
        ! coordinate identifies the column it came from.
        CALL check(.NOT. ANY(ls_x0_hist(1,2) == childset%x(1,:)), &
                   'population, stage 2: and it is none of the children')
    END SUBROUTINE case_population

    ! The distance filter, which is the whole of the balance < 0 path. There
    ! ssm_local_filters walks the population in COST order and takes the first
    ! candidate whose distance to the points already tried is strictly greater
    ! than threshold_local; the candidates that sit on top of a previous local
    ! solution are skipped. The threshold that decides this is not an input:
    ! there is no <threshold_local> element and no field for it in the C
    ! local_options, so the value in force is the 1d-1 ssm_default installs.
    ! With -1d0 -- what create_new_opts leaves in opts1, and what a 10.7 review
    ! believed reached the filter -- no distance can ever be smaller, nothing is
    ! rejected, and the next local search restarts from the solution the
    ! previous one has just returned. Both values are run here so the difference
    ! is the assertion.
    SUBROUTINE case_threshold()
        REAL(KIND=DP), DIMENSION(:), ALLOCATABLE :: x_off, x_on
        INTEGER :: calls_off, calls_on

        CALL run_threshold(-1.0_DP, x_off, calls_off)
        CALL run_threshold(0.1_DP, x_on, calls_on)
        CALL check(calls_off == 2 .AND. calls_on == 2, &
                   'threshold: both fixtures ran two local searches')
        CALL check(ALL(x_off == LS_MARK), &
                   'threshold -1d0: nothing is rejected and the search restarts from the last local solution')
        CALL check(ALL(x_on == 60.0_DP), &
                   'threshold 1d-1: the two members inside the threshold are rejected and the far one is taken')
        CALL check(.NOT. ALL(x_on == x_off), &
                   'threshold: and it is the threshold that decides between them')
    END SUBROUTINE case_threshold

    ! ls_budget_search_cap on its own: the share of what is left, rounded up,
    ! the floor below which the search is skipped, and the caps it leaves alone.
    SUBROUTINE case_budget_cap()
        INTEGER :: c
        LOGICAL :: sk

        CALL ls_budget_search_cap(100, 0_C_LONG_LONG, 5000_C_LONG_LONG, 1, 1_C_LONG_LONG, c, sk)
        CALL check(c == 100 .AND. .NOT. sk, 'budget rule: no <maxevaluation> leaves the cap alone')
        CALL check_cap(100, 1000_C_LONG_LONG, 10_C_LONG_LONG, 1, 1_C_LONG_LONG, 100, .FALSE., &
                       'budget rule: far from the end the cap is <evalmax>')
        CALL check_cap(100, 1000_C_LONG_LONG, 950_C_LONG_LONG, 1, 1_C_LONG_LONG, 50, .FALSE., &
                       'budget rule: one rank, 50 left, the cap is 50')
        CALL check_cap(100, 1000_C_LONG_LONG, 900_C_LONG_LONG, 4, 1_C_LONG_LONG, 25, .FALSE., &
                       'budget rule: four ranks, 100 left, the cap is a quarter of it')
        CALL check_cap(100, 1000_C_LONG_LONG, 990_C_LONG_LONG, 4, 1_C_LONG_LONG, 3, .FALSE., &
                       'budget rule: the share is rounded up (10 left over 4 ranks is 3)')
        CALL check_cap(100, 1000_C_LONG_LONG, 1000_C_LONG_LONG, 1, 1_C_LONG_LONG, 100, .TRUE., &
                       'budget rule: nothing left, the search is skipped')
        CALL check_cap(100, 1000_C_LONG_LONG, 1200_C_LONG_LONG, 1, 1_C_LONG_LONG, 100, .TRUE., &
                       'budget rule: a view past the budget skips it too')
        CALL check_cap(100, 1000_C_LONG_LONG, 990_C_LONG_LONG, 1, 12_C_LONG_LONG, 100, .TRUE., &
                       'budget rule: a share below the solver floor skips the search')
        CALL check_cap(100, 1000_C_LONG_LONG, 988_C_LONG_LONG, 1, 12_C_LONG_LONG, 12, .FALSE., &
                       'budget rule: a share at the floor runs, capped to it')
        CALL check_cap(5, 1000_C_LONG_LONG, 980_C_LONG_LONG, 1, 12_C_LONG_LONG, 5, .FALSE., &
                       'budget rule: a cap below the floor is the solver''s to lift, not this rule''s')
        CALL check_cap(0, 1000_C_LONG_LONG, 950_C_LONG_LONG, 1, 1_C_LONG_LONG, 0, .FALSE., &
                       'budget rule: a cap of 0 (no cap) is not reinterpreted')
        CALL check_cap(0, 1000_C_LONG_LONG, 995_C_LONG_LONG, 1, 12_C_LONG_LONG, 0, .TRUE., &
                       'budget rule: but the skip still applies to it')
        CALL check_cap(100, 1000_C_LONG_LONG, 950_C_LONG_LONG, 0, 1_C_LONG_LONG, 50, .FALSE., &
                       'budget rule: w below 1 counts as 1')
        CALL check_cap(100, 20000000000_C_LONG_LONG, 19999999970_C_LONG_LONG, 1, 1_C_LONG_LONG, 30, .FALSE., &
                       'budget rule: a budget past the default INTEGER range')
    END SUBROUTINE case_budget_cap

    SUBROUTINE check_cap(cap, maxeval, view, w, floor_evals, want_cap, want_skip, what)
        INTEGER, INTENT(IN) :: cap, w, want_cap
        INTEGER(C_LONG_LONG), INTENT(IN) :: maxeval, view, floor_evals
        LOGICAL, INTENT(IN) :: want_skip
        CHARACTER(LEN=*), INTENT(IN) :: what
        INTEGER :: c
        LOGICAL :: sk
        CALL ls_budget_search_cap(cap, maxeval, view, w, floor_evals, c, sk)
        IF (.NOT. want_skip) THEN
            CALL check(c == want_cap .AND. .NOT. sk, what)
        ELSE
            CALL check(sk, what)
        END IF
    END SUBROUTINE check_cap

    ! The real ssm_local_filters with the budget near its end. The fixture is
    ! run_filters' (stage 1, population ranked, <evalmax> 100) with the view and
    ! W the stubs report; the stub records the cap the search was handed.
    SUBROUTINE case_budget_filters()
        INTEGER :: calls, cap_seen, cap_after
        INTEGER(C_LONG) :: capped0, skipped0, asked0
        LOGICAL :: skipped

        ! THE EXCHANGE OFF: every method but saCeSS and COSHADE, every
        ! sequential run. Whatever the budget says -- here none of it is left --
        ! the search runs with its <evalmax>, nothing is asked of ls_budget.c
        ! beyond whether it is armed, and nothing is noted.
        capped0 = stub_ls_capped()
        skipped0 = stub_ls_skipped()
        asked0 = stub_views_asked()
        CALL run_budget('dhc', 1000_C_LONG_LONG, 1000_C_LONG, 4, 0, calls, cap_seen, cap_after, skipped)
        CALL check(calls == 1 .AND. cap_seen == 100 .AND. cap_after == 100 .AND. .NOT. skipped, &
                   'budget, exchange off: the search runs with its <evalmax> even with nothing left')
        CALL run_budget('nl2sol.dn2gb', 1000_C_LONG_LONG, 999_C_LONG, 1, 0, calls, cap_seen, cap_after, skipped)
        CALL check(calls == 1 .AND. cap_seen == 100 .AND. .NOT. skipped, &
                   'budget, exchange off: no floor is applied either')
        CALL check(stub_ls_capped() == capped0 .AND. stub_ls_skipped() == skipped0 .AND. &
                   stub_views_asked() == asked0, &
                   'budget, exchange off: no view is asked and nothing is noted')

        ! ARMED (saCeSS, COSHADE).
        CALL run_budget('dhc', NO_REACH, 0_C_LONG, 1, 1, calls, cap_seen, cap_after, skipped)
        CALL check(calls == 1 .AND. cap_seen == 100 .AND. cap_after == 100 .AND. .NOT. skipped, &
                   'budget: far from the end the search runs with its <evalmax>')
        CALL check(stub_ls_capped() == capped0 .AND. stub_ls_skipped() == skipped0, &
                   'budget: and nothing is noted')
        CALL check(stub_views_asked() == asked0 + 1, 'budget: armed, the view is asked once')

        CALL run_budget('dhc', 1000_C_LONG_LONG, 950_C_LONG, 1, 1, calls, cap_seen, cap_after, skipped)
        CALL check(calls == 1 .AND. cap_seen == 50 .AND. .NOT. skipped, &
                   'budget: 50 left on one rank, the search is handed a cap of 50')
        CALL check(cap_after == 100, 'budget: and <evalmax> is back after it')
        CALL check(stub_ls_capped() == capped0 + 1, 'budget: the capped search is noted')

        CALL run_budget('dhc', 1000_C_LONG_LONG, 900_C_LONG, 4, 1, calls, cap_seen, cap_after, skipped)
        CALL check(calls == 1 .AND. cap_seen == 25 .AND. cap_after == 100, &
                   'budget: 100 left over 4 evaluating ranks, the cap is 25')

        CALL run_budget('dhc', 1000_C_LONG_LONG, 1000_C_LONG, 1, 1, calls, cap_seen, cap_after, skipped)
        CALL check(calls == 0 .AND. skipped .AND. cap_after == 100, &
                   'budget: nothing left, the local solver is not called and the roulette sees the skip')
        CALL check(stub_ls_skipped() == skipped0 + 1, 'budget: the skipped search is noted')

        ! dn2fb on 2 parameters runs at least 3*(2+2) = 12 evaluations.
        CALL run_budget('nl2sol.dn2fb', 1000_C_LONG_LONG, 990_C_LONG, 1, 1, calls, cap_seen, cap_after, skipped)
        CALL check(calls == 0 .AND. skipped, &
                   'budget: 10 left is below the dn2fb floor of 12, the search is skipped')
        CALL run_budget('nl2sol.dn2fb', 1000_C_LONG_LONG, 985_C_LONG, 1, 1, calls, cap_seen, cap_after, skipped)
        CALL check(calls == 1 .AND. cap_seen == 15 .AND. .NOT. skipped, &
                   'budget: 15 left is above it, the search runs capped to 15')
        ! misqp on 2 continuous parameters: 3*(2+1) = 9.
        CALL run_budget('misqp', 1000_C_LONG_LONG, 992_C_LONG, 1, 1, calls, cap_seen, cap_after, skipped)
        CALL check(calls == 0 .AND. skipped, &
                   'budget: 8 left is below the misqp floor of 9, the search is skipped')
        ! dn2gb: 200 whatever the dimension, so with <evalmax> 100 a share of 150
        ! is still below what the search would spend.
        CALL run_budget('nl2sol.dn2gb', 1000_C_LONG_LONG, 850_C_LONG, 1, 1, calls, cap_seen, cap_after, skipped)
        CALL check(calls == 0 .AND. skipped, &
                   'budget: 150 left is below the dn2gb floor of 200, the search is skipped')
    END SUBROUTINE case_budget_filters

    ! One stage-1 call of the real ssm_local_filters on run_filters' fixture,
    ! with <maxevaluation> maxeval, the other ranks' count `others`, w
    ! evaluating ranks and the count exchange armed (1) or not (0). Returns how
    ! many searches the stub saw, the cap it was handed, evals_per_iter after
    ! the call, and whether the search was skipped for want of budget as
    ! COSHADE's roulette tells (the count of skipped searches moved).
    SUBROUTINE run_budget(solver, maxeval, others, w, armed, calls, cap_seen, cap_after, skipped)
        CHARACTER(LEN=*), INTENT(IN) :: solver
        INTEGER(C_LONG_LONG), INTENT(IN) :: maxeval
        INTEGER(C_LONG), INTENT(IN) :: others
        INTEGER, INTENT(IN) :: w, armed
        INTEGER, INTENT(OUT) :: calls, cap_seen, cap_after
        LOGICAL, INTENT(OUT) :: skipped
        TYPE(Refsettype) :: refset, childset
        TYPE(C_PTR) :: exp1
        TYPE(C_FUNPTR) :: fitnessfunction
        TYPE(opts) :: opts1
        TYPE(problem) :: problem1
        TYPE(resultsf) :: results
        TYPE(time_ess) :: time
        TYPE(algorithm_common_vars) :: common_vars
        TYPE(local_solver_help_vars) :: lsv
        REAL(KIND=DP), DIMENSION(:), ALLOCATABLE :: xbest, fbest, fbest_lastiter
        INTEGER, DIMENSION(:), ALLOCATABLE :: refset_change
        INTEGER(C_LONG) :: numeval, others_v, skips_before
        INTEGER(C_LONG), EXTERNAL :: budgetcountlsskipped
        INTEGER(C_INT) :: w_v, armed_v
        INTEGER :: j

        ls_calls = 0
        ls_cap_seen = -1
        IF (ALLOCATED(ls_x0_seen)) DEALLOCATE(ls_x0_seen)
        IF (ALLOCATED(ls_x0_hist)) DEALLOCATE(ls_x0_hist)

        exp1 = C_NULL_PTR
        fitnessfunction = C_NULL_FUNPTR

        opts1%localoptions%empty = 0
        opts1%localoptions%solver = solver
        opts1%localoptions%n2 = 3
        opts1%localoptions%bestx = 0
        opts1%localoptions%balance = 0.5_DP
        opts1%localoptions%threshold_local = 0.0_DP
        opts1%useroptions%iterprint = 0
        opts1%useroptions%tolc = 1.0e-6_DP
        opts1%useroptions%weight = 1.0e6_DP
        opts1%useroptions%maxeval = maxeval
        opts1%globaloptions%dim_refset = NP

        ALLOCATE(problem1%XL(NV)); problem1%XL = -100.0_DP
        ALLOCATE(problem1%XU(NV)); problem1%XU = 100.0_DP
        problem1%ineq = 0
        problem1%int_var = 0
        problem1%bin_var = 0

        ALLOCATE(refset%x(NV, NP))
        ALLOCATE(refset%f(NP)); ALLOCATE(refset%fpen(NP)); ALLOCATE(refset%penalty(NP))
        DO j = 1, NP
            refset%x(:, j) = REAL(j, KIND=DP)
        END DO
        refset%fpen = (/ 5.0_DP, 6.0_DP, 7.0_DP /)
        refset%f = refset%fpen
        refset%penalty = 0.0_DP

        ALLOCATE(childset%x(NV, NP))
        ALLOCATE(childset%f(NP)); ALLOCATE(childset%fpen(NP)); ALLOCATE(childset%penalty(NP))
        ALLOCATE(childset%parent_index(NP))
        DO j = 1, NP
            childset%x(:, j) = REAL(10 * j, KIND=DP)
        END DO
        childset%fpen = (/ 50.0_DP, 60.0_DP, 70.0_DP /)
        childset%f = childset%fpen
        childset%penalty = 0.0_DP
        childset%parent_index = (/ 3, 2, 1 /)

        ALLOCATE(xbest(NV)); xbest = 999.0_DP
        ALLOCATE(fbest(1));  fbest = 1000.0_DP
        ALLOCATE(fbest_lastiter(1)); fbest_lastiter = 1000.0_DP
        ALLOCATE(refset_change(NP)); refset_change = 0

        lsv%stage_1 = 1
        lsv%stage_2 = 0
        lsv%n_minimum = 0
        lsv%n_critical = 1
        lsv%use_bestx = 0
        lsv%evals_per_iter = 100

        common_vars%nvar = NV
        common_vars%NPROC = 1
        common_vars%nconst = 0
        numeval = 0

        others_v = others
        w_v = INT(w, C_INT)
        armed_v = INT(armed, C_INT)
        CALL stub_set_count_others(others_v)
        CALL stub_set_evaluating(w_v)
        CALL stub_set_armed(armed_v)
        ! What COSHADE does to learn that the arm it drew was skipped: the
        ! number of skipped searches before and after (budgetcountlsskipped,
        ! test_nlc_stubs.c). ssm_local_filters has master's dummy arguments.
        skips_before = budgetcountlsskipped()
        CALL ssm_local_filters(exp1, problem1, fitnessfunction, opts1, lsv, common_vars, results, time, &
                childset, xbest, fbest, numeval, fbest_lastiter, refset, refset_change, 0, .TRUE.)
        skipped = (budgetcountlsskipped() .NE. skips_before)
        others_v = 0
        w_v = 1
        armed_v = 0
        CALL stub_set_count_others(others_v)
        CALL stub_set_evaluating(w_v)
        CALL stub_set_armed(armed_v)

        calls = ls_calls
        cap_seen = ls_cap_seen
        cap_after = lsv%evals_per_iter
    END SUBROUTINE run_budget

    ! The fixture of run_filters with the population spread out: members 1 and 2
    ! sit next to each other, member 3 is far away. Member 1 has the best cost,
    ! so the first local search starts there and its solution is recorded; on
    ! the second call member 1 is ON a recorded solution (distance 0) and member
    ! 2 is 0.007 away in the normalised box -- both inside 1d-1 -- while member 3
    ! is 0.42 away. from_refset is used so the population is what gets ranked.
    SUBROUTINE run_threshold(thr, x0_second, calls)
        REAL(KIND=DP), INTENT(IN) :: thr
        REAL(KIND=DP), DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: x0_second
        INTEGER, INTENT(OUT) :: calls
        TYPE(Refsettype) :: refset, childset
        TYPE(C_PTR) :: exp1
        TYPE(C_FUNPTR) :: fitnessfunction
        TYPE(opts) :: opts1
        TYPE(problem) :: problem1
        TYPE(resultsf) :: results
        TYPE(time_ess) :: time
        TYPE(algorithm_common_vars) :: common_vars
        TYPE(local_solver_help_vars) :: lsv
        REAL(KIND=DP), DIMENSION(:), ALLOCATABLE :: xbest, fbest, fbest_lastiter
        INTEGER, DIMENSION(:), ALLOCATABLE :: refset_change
        INTEGER(C_LONG) :: numeval
        INTEGER :: j

        ls_calls = 0
        IF (ALLOCATED(ls_x0_seen)) DEALLOCATE(ls_x0_seen)
        IF (ALLOCATED(ls_x0_hist)) DEALLOCATE(ls_x0_hist)

        exp1 = C_NULL_PTR
        fitnessfunction = C_NULL_FUNPTR

        opts1%localoptions%empty = 0
        opts1%localoptions%solver = 'dhc'
        opts1%localoptions%n2 = 3
        opts1%localoptions%bestx = 0
        opts1%localoptions%balance = 0.5_DP
        opts1%localoptions%threshold_local = thr
        opts1%useroptions%iterprint = 0
        opts1%useroptions%tolc = 1.0e-6_DP
        opts1%useroptions%weight = 1.0e6_DP
        opts1%globaloptions%dim_refset = NP

        ALLOCATE(problem1%XL(NV)); problem1%XL = -100.0_DP
        ALLOCATE(problem1%XU(NV)); problem1%XU = 100.0_DP
        problem1%ineq = 0
        problem1%int_var = 0
        problem1%bin_var = 0

        ALLOCATE(refset%x(NV, NP))
        ALLOCATE(refset%f(NP)); ALLOCATE(refset%fpen(NP)); ALLOCATE(refset%penalty(NP))
        refset%x(:, 1) = 1.0_DP
        refset%x(:, 2) = 2.0_DP
        refset%x(:, 3) = 60.0_DP
        refset%fpen = (/ 5.0_DP, 6.0_DP, 7.0_DP /)
        refset%f = refset%fpen
        refset%penalty = 0.0_DP

        ! Not consulted on the from_refset path, and holding values nothing
        ! else could produce so that a start point taken from it would show.
        ALLOCATE(childset%x(NV, NP))
        ALLOCATE(childset%f(NP)); ALLOCATE(childset%fpen(NP)); ALLOCATE(childset%penalty(NP))
        ALLOCATE(childset%parent_index(NP))
        DO j = 1, NP
            childset%x(:, j) = REAL(10 * j, KIND=DP)
        END DO
        childset%fpen = (/ 50.0_DP, 60.0_DP, 70.0_DP /)
        childset%f = childset%fpen
        childset%penalty = 0.0_DP
        childset%parent_index = (/ 3, 2, 1 /)

        ALLOCATE(xbest(NV)); xbest = 999.0_DP
        ALLOCATE(fbest(1));  fbest = 1000.0_DP
        ALLOCATE(fbest_lastiter(1)); fbest_lastiter = 1000.0_DP
        ALLOCATE(refset_change(NP)); refset_change = 0

        lsv%stage_1 = 1
        lsv%stage_2 = 0
        lsv%n_minimum = 0
        lsv%n_critical = 1
        lsv%use_bestx = 0
        lsv%evals_per_iter = 100

        common_vars%nvar = NV
        common_vars%NPROC = 1
        common_vars%nconst = 0
        numeval = 0

        ! Stage 1: the minloc. Member 1 has the best cost, the stub answers
        ! LS_MARK, and the pair (start point, solution) is what stage 2 measures
        ! its distances against.
        CALL ssm_local_filters(exp1, problem1, fitnessfunction, opts1, lsv, common_vars, results, time, &
                childset, xbest, fbest, numeval, fbest_lastiter, refset, refset_change, 0, .TRUE.)
        ! Stage 2 with balance < 0: the distance filter, and nothing else,
        ! chooses the start point.
        opts1%localoptions%balance = -1.0_DP
        CALL ssm_local_filters(exp1, problem1, fitnessfunction, opts1, lsv, common_vars, results, time, &
                childset, xbest, fbest, numeval, fbest_lastiter, refset, refset_change, 0, .TRUE.)

        calls = ls_calls
        IF (ALLOCATED(x0_second)) DEALLOCATE(x0_second)
        ALLOCATE(x0_second(NV))
        x0_second = ls_x0_hist(:, 2)
    END SUBROUTINE run_threshold

    ! One call of the real ssm_local_filters on a minimal but complete state.
    !   refset  fpen 5, 6, 7   x columns 1.0, 2.0, 3.0
    !   childset fpen 50,60,70 x columns 10.0, 20.0, 30.0, parents 3, 2, 1
    ! Every child is worse than every member of the population, so the two
    ! start points can never be confused, and fbest is worse than both so that
    ! the "minimum beats the incumbent" branch is the one taken.
    SUBROUTINE run_filters(refset, childset, xbest, fbest, pass_flag, flag_value, stage1_mid, stage2_mid)
        TYPE(Refsettype), INTENT(INOUT) :: refset, childset
        REAL(KIND=DP), DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: xbest, fbest
        LOGICAL, INTENT(IN) :: pass_flag, flag_value
        ! The stage flags as ssm_local_filters left them after the FIRST call.
        INTEGER, INTENT(OUT) :: stage1_mid, stage2_mid
        TYPE(C_PTR) :: exp1
        TYPE(C_FUNPTR) :: fitnessfunction
        TYPE(opts) :: opts1
        TYPE(problem) :: problem1
        TYPE(resultsf) :: results
        TYPE(time_ess) :: time
        TYPE(algorithm_common_vars) :: common_vars
        TYPE(local_solver_help_vars) :: lsv
        REAL(KIND=DP), DIMENSION(:), ALLOCATABLE :: fbest_lastiter
        INTEGER, DIMENSION(:), ALLOCATABLE :: refset_change
        INTEGER(C_LONG) :: numeval
        INTEGER :: j

        ls_calls = 0
        IF (ALLOCATED(ls_x0_seen)) DEALLOCATE(ls_x0_seen)
        IF (ALLOCATED(ls_x0_hist)) DEALLOCATE(ls_x0_hist)

        exp1 = C_NULL_PTR
        fitnessfunction = C_NULL_FUNPTR

        opts1%localoptions%empty = 0
        opts1%localoptions%solver = 'dhc'
        opts1%localoptions%n2 = 3
        opts1%localoptions%bestx = 0
        opts1%localoptions%balance = 0.5_DP
        opts1%localoptions%threshold_local = 0.0_DP
        opts1%useroptions%iterprint = 0
        opts1%useroptions%tolc = 1.0e-6_DP
        opts1%useroptions%weight = 1.0e6_DP
        opts1%globaloptions%dim_refset = NP

        ALLOCATE(problem1%XL(NV)); problem1%XL = -100.0_DP
        ALLOCATE(problem1%XU(NV)); problem1%XU = 100.0_DP
        problem1%ineq = 0
        problem1%int_var = 0
        problem1%bin_var = 0

        ALLOCATE(refset%x(NV, NP))
        ALLOCATE(refset%f(NP)); ALLOCATE(refset%fpen(NP)); ALLOCATE(refset%penalty(NP))
        DO j = 1, NP
            refset%x(:, j) = REAL(j, KIND=DP)
        END DO
        refset%fpen = (/ 5.0_DP, 6.0_DP, 7.0_DP /)
        refset%f = refset%fpen
        refset%penalty = 0.0_DP

        ALLOCATE(childset%x(NV, NP))
        ALLOCATE(childset%f(NP)); ALLOCATE(childset%fpen(NP)); ALLOCATE(childset%penalty(NP))
        ALLOCATE(childset%parent_index(NP))
        DO j = 1, NP
            childset%x(:, j) = REAL(10 * j, KIND=DP)
        END DO
        childset%fpen = (/ 50.0_DP, 60.0_DP, 70.0_DP /)
        childset%f = childset%fpen
        childset%penalty = 0.0_DP
        childset%parent_index = (/ 3, 2, 1 /)

        ALLOCATE(xbest(NV)); xbest = 999.0_DP
        ALLOCATE(fbest(1));  fbest = 1000.0_DP
        ALLOCATE(fbest_lastiter(1)); fbest_lastiter = 1000.0_DP
        ALLOCATE(refset_change(NP)); refset_change = 0

        lsv%stage_1 = 1
        lsv%stage_2 = 0
        lsv%n_minimum = 0
        lsv%n_critical = 1
        lsv%use_bestx = 0
        lsv%evals_per_iter = 100

        common_vars%nvar = NV
        common_vars%NPROC = 1
        common_vars%nconst = 0
        numeval = 0

        IF (pass_flag) THEN
            CALL ssm_local_filters(exp1, problem1, fitnessfunction, opts1, lsv, common_vars, results, time, &
                    childset, xbest, fbest, numeval, fbest_lastiter, refset, refset_change, 0, flag_value)
        ELSE
            CALL ssm_local_filters(exp1, problem1, fitnessfunction, opts1, lsv, common_vars, results, time, &
                    childset, xbest, fbest, numeval, fbest_lastiter, refset, refset_change, 0)
        END IF

        ! --- second call, same fixture, stage 2 ---
        ! ssm_local_filters set stage_1 = 0 and stage_2 = 1 on its way out, so
        ! this call takes the balance-ranking branch instead of the minloc.
        stage1_mid = lsv%stage_1
        stage2_mid = lsv%stage_2
        ! balance = 1 makes the score PURE DISTANCE. At the 0.5 of the first
        ! call the two rankings are exact reverses of each other on this
        ! fixture, so every member scores the same and minloc would answer with
        ! column 1 whatever the code under test did: a tie is not a test.
        opts1%localoptions%balance = 1.0_DP
        IF (pass_flag) THEN
            CALL ssm_local_filters(exp1, problem1, fitnessfunction, opts1, lsv, common_vars, results, time, &
                    childset, xbest, fbest, numeval, fbest_lastiter, refset, refset_change, 0, flag_value)
        ELSE
            CALL ssm_local_filters(exp1, problem1, fitnessfunction, opts1, lsv, common_vars, results, time, &
                    childset, xbest, fbest, numeval, fbest_lastiter, refset, refset_change, 0)
        END IF
    END SUBROUTINE run_filters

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

END PROGRAM test_shade_ls_point
