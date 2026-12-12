! Layer 1c: the configured <solver> must survive.
!
! Design decision D-B: a run whose XML names a local solver gets that solver.
! The roulette in generate_settings_coshade -- and its sibling in shade.f90 --
! is the fallback for a run that names none, not an override of what was asked
! for. Before the fix every coshade slave drew a solver at random no matter
! what <local_options><solver> said, so the option was silently inert and no
! coshade measurement could be attributed to a solver.
!
! generate_settings_coshade is compiled FROM THE REAL SOURCE: run_all_tests.sh
! extracts it verbatim into generate_settings_coshade.inc and the wrapper
! module below includes it. A copy of the subroutine would pass while the
! shipped one stayed broken; this way the test breaks loudly if the subroutine
! is renamed or moved. The extraction is needed because the body of
! parallelscattersearchfunctions.f90 sits entirely inside #ifdef MPI2 and
! pulls in the MPI module plus most of the C side to link.

! ----------------------------------------------------------------------
! Deterministic stand-in for the GSL uniform draw.
! ----------------------------------------------------------------------
MODULE rng_stub
    IMPLICIT NONE
    DOUBLE PRECISION :: rng_value = 0.5d0
END MODULE rng_stub


! ----------------------------------------------------------------------
! The unit under test, verbatim from parallelscattersearchfunctions.f90.
! ----------------------------------------------------------------------
MODULE coshade_settings_under_test
    USE scattersearchtypes
    USE common_functions
    IMPLICIT NONE
CONTAINS
    INCLUDE 'generate_settings_coshade.inc'
END MODULE coshade_settings_under_test


! ----------------------------------------------------------------------
! The C symbols common_functions references. Only the uniform draw is ever
! reached here; the rest exist so the module links.
! ----------------------------------------------------------------------
DOUBLE PRECISION FUNCTION getrngrandomserial(exp1)
    USE iso_c_binding
    USE rng_stub
    IMPLICIT NONE
    TYPE(C_PTR) :: exp1
    getrngrandomserial = rng_value
END FUNCTION getrngrandomserial

DOUBLE PRECISION FUNCTION rgauss(exp1, mu, sigma)
    USE iso_c_binding
    IMPLICIT NONE
    TYPE(C_PTR) :: exp1
    DOUBLE PRECISION :: mu, sigma
    rgauss = mu + sigma * 0.0d0
END FUNCTION rgauss

DOUBLE PRECISION FUNCTION rcauchy(exp1, median, c_scale)
    USE iso_c_binding
    IMPLICIT NONE
    TYPE(C_PTR) :: exp1
    DOUBLE PRECISION :: median, c_scale
    rcauchy = median + c_scale * 0.0d0
END FUNCTION rcauchy

INTEGER FUNCTION returnseedcounter(exp1)
    USE iso_c_binding
    IMPLICIT NONE
    TYPE(C_PTR) :: exp1
    returnseedcounter = 0
END FUNCTION returnseedcounter

SUBROUTINE returnseed(exp1, seed)
    USE iso_c_binding
    IMPLICIT NONE
    TYPE(C_PTR) :: exp1
    DOUBLE PRECISION :: seed
    seed = 0.0d0
END SUBROUTINE returnseed


! run_has_no_evaluable_point asks the run-time budget guard whether it has
! latched, so common_functions references this one too. Not latched is the
! ordinary state and the one this test is about.
INTEGER FUNCTION lsbudgetlatchedwhy()
    IMPLICIT NONE
    lsbudgetlatchedwhy = 0
END FUNCTION lsbudgetlatchedwhy

PROGRAM test_solver_roulette
    USE iso_c_binding
    USE scattersearchtypes
    USE common_functions
    USE coshade_settings_under_test
    USE rng_stub
    IMPLICIT NONE

    INTEGER :: fails, k
    CHARACTER(kind=C_CHAR, len=20) :: solver
    TYPE(C_PTR) :: exp1
    INTEGER :: n2, max_evals
    DOUBLE PRECISION :: balance
    CHARACTER(LEN=12), DIMENSION(5) :: roulette_names
    DOUBLE PRECISION, DIMENSION(5) :: draws
    LOGICAL :: seen

    fails = 0
    exp1 = C_NULL_PTR
    roulette_names = (/ 'dhc         ', 'nlopt.SBPLX ', 'nlopt.BOBYQA', &
                        'nlopt.PRAXIS', 'cmaes       ' /)
    ! rand_index(r,5) maps these to 1..5, i.e. to the five names in order.
    draws = (/ 0.1d0, 0.3d0, 0.5d0, 0.7d0, 0.9d0 /)

    ! ------------------------------------------------------------------
    ! solver_is_configured: what "no solver" looks like in that buffer.
    !
    ! The C side fills a CHARACTER(len=20, kind=C_CHAR) with
    ! hpcopt_copy_fortran_str, so an absent <solver> arrives as a NUL in byte 1
    ! and blanks after it. LEN_TRIM of that is 1, not 0 -- a NUL is not a
    ! blank -- which is why the obvious LEN_TRIM(solver) .GT. 0 test would call
    ! an unconfigured run configured.
    ! ------------------------------------------------------------------
    CALL check(.NOT. solver_is_configured(''), 'empty literal is not configured', fails)
    CALL check(.NOT. solver_is_configured('    '), 'all blanks is not configured', fails)
    CALL check(.NOT. solver_is_configured(C_NULL_CHAR), 'a lone NUL is not configured', fails)
    CALL check(.NOT. solver_is_configured(C_NULL_CHAR//'dhc                '), &
               'a leading NUL ends the string: not configured', fails)
    CALL check(.NOT. solver_is_configured('  '//C_NULL_CHAR//'dhc  '), &
               'blanks then NUL: not configured', fails)
    CALL check(solver_is_configured('dhc'), 'dhc is configured', fails)
    CALL check(solver_is_configured('dhc'//C_NULL_CHAR//'                '), &
               'NUL-terminated dhc is configured', fails)
    CALL check(solver_is_configured('nl2sol.dn2gb        '), &
               'blank-padded name is configured', fails)

    ! ------------------------------------------------------------------
    ! solver_name_len: the printable name in that buffer stops at the NUL
    ! too. TRIM alone strips blanks only, so TRIM("dhc"//NUL//blanks) is
    ! "dhc"//NUL and writing it drops a NUL into the middle of the log line.
    ! ------------------------------------------------------------------
    CALL check(solver_name_len('dhc'//C_NULL_CHAR//'                ') .EQ. 3, &
               'solver_name_len stops at the NUL', fails)
    CALL check(solver_name_len('dhc                 ') .EQ. 3, &
               'solver_name_len trims blanks with no NUL', fails)
    CALL check(solver_name_len(C_NULL_CHAR//'dhc                ') .EQ. 0, &
               'solver_name_len of a leading NUL is 0', fails)
    CALL check(solver_name_len('                    ') .EQ. 0, &
               'solver_name_len of all blanks is 0', fails)
    CALL check(solver_name_len('nl2sol.dn2gb'//C_NULL_CHAR) .EQ. 12, &
               'solver_name_len of the longest name', fails)

    ! ------------------------------------------------------------------
    ! A configured solver survives generate_settings_coshade.
    ! ------------------------------------------------------------------
    rng_value = 0.5d0
    solver = 'fides'
    n2 = -1
    max_evals = -1
    balance = -1.0d0
    CALL generate_settings_coshade(exp1, 1, 5, 0.01d0, 0.1d0, 10, 1000, n2, balance, max_evals, solver)
    CALL check(TRIM(solver) .EQ. 'fides', 'configured solver survives the roulette', fails)
    ! Only the solver pick is gated: the rest of the per-slave heterogeneity
    ! must still be drawn, or a configured solver would also freeze n2/balance.
    CALL check(n2 .GE. 1 .AND. n2 .LE. 6, 'n2 is still drawn when the solver is configured', fails)
    CALL check(max_evals .GT. 10, 'max_evals is still drawn when the solver is configured', fails)
    CALL check(balance .GT. 0.0d0, 'balance is still drawn when the solver is configured', fails)

    ! The same, NUL-terminated the way C delivers it.
    solver = 'fides.gn'//C_NULL_CHAR
    CALL generate_settings_coshade(exp1, 1, 5, 0.01d0, 0.1d0, 10, 1000, n2, balance, max_evals, solver)
    CALL check(solver(1:8) .EQ. 'fides.gn', 'NUL-terminated configured solver survives', fails)

    ! ------------------------------------------------------------------
    ! With no solver configured the roulette still runs, and still picks
    ! from the five names. Task 10.3 will make the weights adaptive, so the
    ! code path has to stay alive, not just stay unused.
    ! ------------------------------------------------------------------
    DO k = 1, 5
        rng_value = draws(k)
        solver = ''
        CALL generate_settings_coshade(exp1, 1, 5, 0.01d0, 0.1d0, 10, 1000, n2, balance, max_evals, solver)
        CALL check(TRIM(solver) .EQ. TRIM(roulette_names(k)), &
                   'empty solver gets the roulette pick '//TRIM(roulette_names(k)), fails)
    END DO

    ! The buffer as C really leaves it for an absent <solver>: NUL first.
    DO k = 1, 5
        rng_value = draws(k)
        solver = C_NULL_CHAR
        CALL generate_settings_coshade(exp1, 1, 5, 0.01d0, 0.1d0, 10, 1000, n2, balance, max_evals, solver)
        seen = .FALSE.
        IF (TRIM(solver) .EQ. TRIM(roulette_names(k))) seen = .TRUE.
        CALL check(seen, 'NUL-only solver gets the roulette pick '//TRIM(roulette_names(k)), fails)
    END DO

    IF (fails .GT. 0) THEN
        PRINT *, 'test_solver_roulette: FAILED', fails
        STOP 1
    END IF
    PRINT *, 'test_solver_roulette: PASSED (0 failures)'

CONTAINS

    SUBROUTINE check(cond, msg, nfail)
        IMPLICIT NONE
        LOGICAL, INTENT(IN) :: cond
        CHARACTER(LEN=*), INTENT(IN) :: msg
        INTEGER, INTENT(INOUT) :: nfail
        IF (.NOT. cond) THEN
            PRINT *, '  FAIL: ', msg
            nfail = nfail + 1
        END IF
    END SUBROUTINE check

END PROGRAM test_solver_roulette
