! RUN_MISQP handed MISQP the RAW constraint vector the benchmark returns.
!
! MISQP's constraint vector is not that vector: its first ME entries are the
! equalities g_j(x) = 0 and the rest are inequalities in the form g_j(x) >= 0.
! The eSS instead bounds the raw vector with CL <= nlc <= CU, so the two only
! agree by accident. On the shipped MINLP template (cl = -inf,-inf,-inf,
! cu = 8,10,5) handing over the raw vector tells MISQP "nlc >= 0", which every
! point of the box satisfies: the three real constraints were invisible and
! MISQP optimised the objective over the box alone. The translation was in the
! tree all along, as commented-out MATLAB inside the empty fobj_misqp stub.
!
! misqp_constraint_map is that translation, and misqp_map_constraints applies
! it; both are extracted VERBATIM from misqp_interface.f90 by
! run_all_tests.sh, as test_misqp_exitflag.f90 does with misqp_exit_status, so
! a copy cannot stay green while the shipped routine rots.
!
! RED before the fix: there was no map at all, and a raw constraint value of 9
! against an upper bound of 8 -- a violation -- reached MISQP as +9, i.e. as
! comfortably feasible. The case at the end of this file is that one.
!
!   gfortran -cpp -std=legacy -o t scattersearchtypes.f90 \
!            test_misqp_mapping.f90 && ./t
MODULE misqp_map_host
    USE scattersearchtypes
    IMPLICIT NONE
CONTAINS
#include "misqp_constraint_map.inc"
END MODULE misqp_map_host

PROGRAM test_misqp_mapping
    USE scattersearchtypes
    USE misqp_map_host
    IMPLICIT NONE
    INTEGER, PARAMETER :: DP = SELECTED_REAL_KIND(P=PRECISION_D, R=RANGE_D)
    REAL(KIND=DP), PARAMETER :: TOL = 1.0e-12_DP
    ! The eSS feasibility tolerance, opts1%useroptions%tolc, which is the
    ! number RUN_MISQP compares misqp_max_violation against and the one
    ! round 6 checked its answers with.
    REAL(KIND=DP), PARAMETER :: TOLC = 1.0e-5_DP
    REAL(KIND=DP) :: C_INF, C_MINF
    REAL(KIND=DP), DIMENSION(:), ALLOCATABLE :: CL, CU, nlc, g_misqp, row_sign, row_off
    REAL(KIND=DP), DIMENSION(:), ALLOCATABLE :: gv
    REAL(KIND=DP) :: zero
    INTEGER, DIMENSION(:), ALLOCATABLE :: N_UPPER, N_LOWER, row_src
    INTEGER :: failures, n, int_var, bin_var, ncont, m

    failures = 0
    C_INF  =  1.0e30_DP
    C_MINF = -1.0e30_DP

    ! ------------------------------------------------------------------
    ! The variable partition MISQP works to: the first N-NINT-NBIN
    ! coordinates are the continuous ones, then the binary ones, then the
    ! non-binary integers. RUN_MISQP passes x straight through and derives
    ! ncont this way, and the library agrees: asked to print its own header on
    ! the dim-4 template (three integer variables) it reports NCONT = 1,
    ! NINT = 3, NBIN = 0.
    ! Four variables, the last two integer:
    ! ------------------------------------------------------------------
    ! misqp_continuous_count is the shipped rule, extracted verbatim from
    ! misqp_interface.f90 with the map below. The assertions name the ANSWER,
    ! so they fail if the rule changes; they used to recompute
    ! n - int_var - bin_var here and compare it with itself, which is a
    ! tautology that passes whatever the shipped sites do.
    n = 4
    int_var = 2
    bin_var = 0
    ncont = misqp_continuous_count(n, int_var, bin_var)
    CALL check(ncont == 2, 'four variables with two integers leave two continuous')
    ! The shipped MINLP template: dim 4, int_var 3, bin_var 0. This is the
    ! partition the library itself reported on it (NCONT = 1, NINT = 3,
    ! NBIN = 0), so it is the one number in this block with external evidence.
    CALL check(misqp_continuous_count(4, 3, 0) == 1, &
               'the MINLP template (dim 4, 3 integers) has one continuous coordinate')
    ! Two binaries and no integers, dimension 6.
    CALL check(misqp_continuous_count(6, 0, 2) == 4, &
               'six variables with two binaries leave four continuous')
    ! One finite-difference gradient is one evaluation per continuous
    ! coordinate: the integer directions are MISQP's own business (it asks for
    ! function values at neighbouring grid points through ifail = -1). So this
    ! is also the count misqp_effective_eval_cap builds its floor from, and
    ! call_misqp now derives it from the same function.
    CALL check(misqp_continuous_count(4, 2, 0) == 2, &
               'the finite-difference gradient spans the continuous block only')

    ! ------------------------------------------------------------------
    ! Case 1: the same four-variable problem with four raw constraints --
    ! one equality, one bounded above, one bounded below, one two-sided --
    ! which is every shape the map has to cover.
    !
    !   raw 1:  equality                     cl =  0    cu = 0
    !   raw 2:  upper bound only             cl = -inf  cu = 8
    !   raw 3:  lower bound only             cl = -2    cu = +inf
    !   raw 4:  two-sided                    cl =  1    cu = 5
    !
    ! N_UPPER and N_LOWER are what ssm_aux_local_misqp builds: the raw indices
    ! with a finite bound, with the first neq dropped (MISQP takes the
    ! equalities separately, through me).
    ! ------------------------------------------------------------------
    ALLOCATE(CL(4), CU(4))
    CL = (/  0.0_DP, C_MINF, -2.0_DP, 1.0_DP /)
    CU = (/  0.0_DP, 8.0_DP,  C_INF,  5.0_DP /)
    ALLOCATE(N_UPPER(2)); N_UPPER = (/ 2, 4 /)
    ALLOCATE(N_LOWER(2)); N_LOWER = (/ 3, 4 /)

    CALL misqp_constraint_map(CL, CU, N_UPPER, N_LOWER, 1, row_src, row_sign, row_off)
    m = size(row_src)
    CALL check(m == 5, 'one equality plus two upper plus two lower bounds are five MISQP rows')

    ! The row ORDER is the one m and me already assume: equalities, then the
    ! upper bounds, then the lower bounds.
    CALL check(row_src(1) == 1, 'row 1 is the equality')
    CALL check(ABS(row_sign(1) - 1.0_DP) < TOL, 'the equality passes through with sign +1')
    CALL check(ABS(row_off(1)) < TOL, 'the equality passes through with no offset')

    CALL check(row_src(2) == 2, 'row 2 is raw constraint 2, the first upper bound')
    CALL check(ABS(row_sign(2) + 1.0_DP) < TOL, 'an upper bound changes sign')
    CALL check(ABS(row_off(2) - 8.0_DP) < TOL, 'an upper bound offsets by cu')
    CALL check(row_src(3) == 4, 'row 3 is raw constraint 4, the second upper bound')
    CALL check(ABS(row_off(3) - 5.0_DP) < TOL, 'the second upper bound offsets by its own cu')

    CALL check(row_src(4) == 3, 'row 4 is raw constraint 3, the first lower bound')
    CALL check(ABS(row_sign(4) - 1.0_DP) < TOL, 'a lower bound keeps the sign')
    CALL check(ABS(row_off(4) + (-2.0_DP)) < TOL, 'a lower bound offsets by -cl')
    CALL check(row_src(5) == 4, 'row 5 is raw constraint 4 again, now as a lower bound')
    CALL check(ABS(row_off(5) + 1.0_DP) < TOL, 'the two-sided constraint gives two rows of one raw entry')

    ! And the values. nlc is one point's raw constraint vector; every row of
    ! the result must be >= 0 exactly when that bound is satisfied.
    ALLOCATE(nlc(4), g_misqp(m))
    nlc = (/ 0.5_DP, 3.0_DP, -1.0_DP, 2.0_DP /)
    g_misqp = 0.0_DP
    CALL misqp_map_constraints(nlc, row_src, row_sign, row_off, g_misqp)
    CALL check(ABS(g_misqp(1) - 0.5_DP) < TOL, 'the equality row is the raw value')
    CALL check(ABS(g_misqp(2) - 5.0_DP) < TOL, 'cu - nlc for the first upper bound')
    CALL check(ABS(g_misqp(3) - 3.0_DP) < TOL, 'cu - nlc for the second upper bound')
    CALL check(ABS(g_misqp(4) - 1.0_DP) < TOL, 'nlc - cl for the lower bound')
    CALL check(ABS(g_misqp(5) - 1.0_DP) < TOL, 'nlc - cl for the two-sided constraint')

    ! The case the missing map got wrong. Raw value 9 against cu = 8 is a
    ! violation of 1; MISQP has to see a NEGATIVE row for it. Handed the raw
    ! vector it saw +9 and called the point feasible.
    nlc(2) = 9.0_DP
    CALL misqp_map_constraints(nlc, row_src, row_sign, row_off, g_misqp)
    CALL check(g_misqp(2) < 0.0_DP, 'a violated upper bound reaches MISQP as a negative row')
    CALL check(ABS(g_misqp(2) + 1.0_DP) < TOL, 'and by exactly the amount of the violation')
    CALL check(nlc(2) > 0.0_DP, 'while the raw value itself is positive, which is the old bug')

    DEALLOCATE(CL, CU, N_UPPER, N_LOWER, nlc, g_misqp)
    DEALLOCATE(row_src, row_sign, row_off)

    ! ------------------------------------------------------------------
    ! Case 2: the shipped MINLP template itself -- cl = -inf,-inf,-inf,
    ! cu = 8,10,5, no equalities. ssm_aux_local_misqp drops every entry whose
    ! bound is infinite, so N_LOWER comes back unallocated.
    ! ------------------------------------------------------------------
    ALLOCATE(CL(3), CU(3))
    CL = C_MINF
    CU = (/ 8.0_DP, 10.0_DP, 5.0_DP /)
    ALLOCATE(N_UPPER(3)); N_UPPER = (/ 1, 2, 3 /)
    CALL misqp_constraint_map(CL, CU, N_UPPER, N_LOWER, 0, row_src, row_sign, row_off)
    CALL check(size(row_src) == 3, 'the MINLP template has three MISQP rows')
    CALL check(row_src(1) == 1 .AND. row_src(2) == 2, 'an unallocated N_LOWER adds no rows')

    ALLOCATE(nlc(3), g_misqp(3))
    ! The raw constraints at the declared optimum (sqrt(5), 0, 1, 0), where the
    ! third one is active.
    nlc = (/ 7.2360679775_DP, 7.0_DP, 5.0_DP /)
    CALL misqp_map_constraints(nlc, row_src, row_sign, row_off, g_misqp)
    CALL check(g_misqp(1) > 0.0_DP, 'the optimum satisfies the first constraint')
    CALL check(g_misqp(2) > 0.0_DP, 'the optimum satisfies the second constraint')
    CALL check(ABS(g_misqp(3)) < 1.0e-9_DP, 'the third constraint is active at the optimum')

    ! The point misqp actually reached with the raw vector, f = -67.125: every
    ! row of it has to come back negative.
    nlc = (/ 44.8125_DP, 47.5625_DP, 45.5625_DP /)
    CALL misqp_map_constraints(nlc, row_src, row_sign, row_off, g_misqp)
    CALL check(g_misqp(1) < 0.0_DP .AND. g_misqp(2) < 0.0_DP .AND. g_misqp(3) < 0.0_DP, &
               'the point the raw vector led to is infeasible in every row')


    ! ------------------------------------------------------------------
    ! Case 3: the violation measure. RUN_MISQP used to keep its best iterate
    ! by objective value alone, which on a constrained problem prefers the
    ! point that breaks a constraint; it now prefers the best FEASIBLE one and
    ! falls back to the objective best only when no iterate was feasible.
    ! misqp_max_violation is the test it makes, on MISQP's own rows: entries
    ! 1..me are equalities (violated by ABS(g)) and the rest inequalities
    ! g >= 0 (violated by -g).
    ! ------------------------------------------------------------------
    ALLOCATE(gv(3))
    gv = (/ 5.0_DP, 3.0_DP, 1.0_DP /)
    CALL check(misqp_max_violation(gv, 3, 0) == 0.0_DP, &
               'three satisfied inequality rows violate nothing')
    CALL check(misqp_max_violation(gv, 3, 0) <= TOLC, &
               'and therefore count as feasible')

    gv = (/ 5.0_DP, -1.5_DP, 1.0_DP /)
    CALL check(ABS(misqp_max_violation(gv, 3, 0) - 1.5_DP) < TOL, &
               'a negative inequality row is violated by its own magnitude')
    CALL check(misqp_max_violation(gv, 3, 0) > TOLC, &
               'and therefore counts as infeasible')

    ! The answer the reruns report on the shipped MINLP template: the third
    ! constraint is active and the point sits just inside tolc.
    gv = (/ 0.7639320225_DP, 3.0_DP, -9.98e-6_DP /)
    CALL check(misqp_max_violation(gv, 3, 0) <= TOLC, &
               'the reported optimum of the MINLP template is feasible within tolc')

    ! The point the objective-best rule used to return instead: fval = -45.58
    ! with all three rows negative (violations 2.6 / 2.5 / 5.5, instrumented).
    gv = (/ -2.6_DP, -2.5_DP, -5.5_DP /)
    CALL check(ABS(misqp_max_violation(gv, 3, 0) - 5.5_DP) < TOL, &
               'the worst row is the one reported, not the first')
    CALL check(misqp_max_violation(gv, 3, 0) > TOLC, &
               'the cheaper point the old rule preferred is rejected as infeasible')
    DEALLOCATE(gv)

    ! An equality is violated in BOTH directions. Nothing in the tree exercises
    ! the me-first path yet (see internal note 2026-09-12-misqp), so this is the
    ! one place the sign convention for it is pinned at all.
    ALLOCATE(gv(2))
    gv = (/ 1.0e-3_DP, 4.0_DP /)
    CALL check(ABS(misqp_max_violation(gv, 2, 1) - 1.0e-3_DP) < TOL, &
               'a positive equality row is a violation of that size')
    gv = (/ -1.0e-3_DP, 4.0_DP /)
    CALL check(ABS(misqp_max_violation(gv, 2, 1) - 1.0e-3_DP) < TOL, &
               'and so is a negative one')
    ! The same vector read as two inequalities: -1e-3 is a violation, +1e-3
    ! is not. Which is exactly what me has to change.
    CALL check(ABS(misqp_max_violation(gv, 2, 0) - 1.0e-3_DP) < TOL, &
               'as an inequality a negative row is still a violation')
    gv = (/ 1.0e-3_DP, 4.0_DP /)
    CALL check(misqp_max_violation(gv, 2, 0) == 0.0_DP, &
               'but a positive inequality row is not')
    DEALLOCATE(gv)

    ! A problem with no rows has nothing to violate, so every point is
    ! feasible and the unconstrained path keeps returning the objective best.
    ALLOCATE(gv(1)); gv = 0.0_DP
    CALL check(misqp_max_violation(gv, 0, 0) == 0.0_DP, &
               'a problem with no constraint rows violates nothing')

    ! A row that is not a number is not a row anybody can call feasible, and
    ! every comparison against a NaN is false -- so it has to be caught
    ! explicitly or it would read as a violation of zero.
    zero = 0.0_DP
    gv(1) = zero / zero
    CALL check(misqp_max_violation(gv, 1, 0) > TOLC, &
               'a NaN constraint row is never feasible')
    DEALLOCATE(gv)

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

END PROGRAM test_misqp_mapping
