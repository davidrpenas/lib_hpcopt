! src/method_module_fortran/eSS/coshade_init.f90
! The size of COSHADE's shared initial population, from a measured evaluation
! cost. Pure, so the rule is
! testable without MPI.
MODULE coshade_init
    USE iso_c_binding
    USE coshade_profiles, ONLY: COSHADE_POPULATION_FACTOR, COSHADE_INIT_TIME_FRACTION, COSHADE_PROBE_POINTS
    IMPLICIT NONE
    ! problem_specifications writes 1e12 into a budget the user left unset.
    REAL(C_DOUBLE), PARAMETER :: COSHADE_TIME_UNSET = 1.0d11
    INTEGER, PARAMETER :: COSHADE_NP0_RULE_EVALS = 1, COSHADE_NP0_RULE_TIME = 2, COSHADE_NP0_RULE_FLOOR = 3
    ! The generator needs three probe-sized blocks (Sobol, opposition, uniform):
    ! init_population_generate returns 1 for anything smaller.
    INTEGER, PARAMETER :: COSHADE_NP0_MIN = 3 * COSHADE_PROBE_POINTS
CONTAINS

    ! NP0 = min(18*nvar, floor(f*maxtime/t_eval)), f = COSHADE_INIT_TIME_FRACTION.
    ! THE BOUND IS ONE WORKER GENERATION: every worker evaluates NP0 trial
    ! vectors per generation on its own, so no NPROC factor -- the old
    ! f*maxtime*NPROC/t_eval bounded the collective init, which the ranks
    ! share, and let B1 (nvar 1759, 1.2 s per evaluation) keep 31662 points.
    ! The nvar floor is gone for the same reason: a floor the budget cannot
    ! pay is one generation that never ends. The rule id names the bound that
    ! actually bound.
    PURE SUBROUTINE coshade_initial_population_size(nvar, maxtime, t_eval, np0, rule)
        IMPLICIT NONE
        INTEGER, INTENT(IN) :: nvar
        REAL(C_DOUBLE), INTENT(IN) :: maxtime, t_eval
        INTEGER, INTENT(OUT) :: np0, rule
        REAL(C_DOUBLE) :: cap

        np0 = COSHADE_POPULATION_FACTOR * nvar
        rule = COSHADE_NP0_RULE_EVALS
        if ((maxtime .GT. 0.0d0) .AND. (maxtime .LT. COSHADE_TIME_UNSET) .AND. (t_eval .GT. 0.0d0)) then
            cap = COSHADE_INIT_TIME_FRACTION * maxtime / t_eval
            if (cap .LT. REAL(np0, C_DOUBLE)) then
                np0 = INT(FLOOR(cap))
                rule = COSHADE_NP0_RULE_TIME
            end if
        end if
        if (np0 .LT. COSHADE_NP0_MIN) then
            np0 = COSHADE_NP0_MIN
            rule = COSHADE_NP0_RULE_FLOOR
        end if
    END SUBROUTINE coshade_initial_population_size

    ! Mean of the probe times of every rank, value 1 of each rank discarded:
    ! the first evaluation pays the JIT (VEP) or the model load (PEtab).
    ! `times` is rank-major, n values per rank. The MEAN and not the median:
    ! N evaluations cost N times the mean, and on a bimodal cost (B1: 55-59 %
    ! of random points fail fast) the median is whichever mode has more
    ! samples -- 0.16 s or 1.0 s for the same problem depending on the seed.
    PURE FUNCTION coshade_probe_mean(times, n, nranks) RESULT(t)
        IMPLICIT NONE
        REAL(C_DOUBLE), DIMENSION(:), INTENT(IN) :: times
        INTEGER, INTENT(IN) :: n, nranks
        REAL(C_DOUBLE) :: t
        REAL(C_DOUBLE) :: s
        INTEGER :: r, i, nr, first, cnt

        t = 0.0d0
        if ((SIZE(times) .LT. 1) .OR. (n .LT. 1) .OR. (nranks .LT. 1)) RETURN
        ! only the ranks the array actually holds
        nr = MIN(nranks, SIZE(times) / n)
        if (nr .LT. 1) RETURN
        first = 2
        if (n .LT. 2) first = 1
        s = 0.0d0
        cnt = 0
        DO r = 1, nr
            DO i = first, n
                s = s + times((r - 1) * n + i)
                cnt = cnt + 1
            END DO
        END DO
        if (cnt .GT. 0) t = s / REAL(cnt, C_DOUBLE)
    END FUNCTION coshade_probe_mean

END MODULE coshade_init
