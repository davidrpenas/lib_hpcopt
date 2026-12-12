! src/method_module_fortran/eSS/coshade_profiles.f90
! The per-worker configuration of COSHADE: profile
! ranges as named constants, the draw, and the 12-double message the master
! and the workers exchange on tag 155. Nothing here talks to MPI.
MODULE coshade_profiles
    USE iso_c_binding
    USE common_functions, ONLY: RETURN_RANDOM_NUMBER, rand_index
    IMPLICIT NONE

    INTEGER, PARAMETER :: COSHADE_SETTINGS_LEN = 12
    INTEGER, PARAMETER :: COSHADE_PROFILE_INTENSIVE = 1, COSHADE_PROFILE_BALANCED = 2, COSHADE_PROFILE_DIVERSE = 3
    ! solver_a / solver_b of a settings record are POSITIONS in <local_solvers>
    ! (1 = the first name, 2 = the second), not solver ids: the input names the
    ! pair, every rank reads the same input, and nothing here names a solver.
    INTEGER, PARAMETER :: COSHADE_ARM_FIRST = 1, COSHADE_ARM_SECOND = 2
    REAL(C_DOUBLE), PARAMETER, DIMENSION(3) :: COSHADE_BALANCE_LO = (/ 0.0d0, 0.1d0, 0.1d0 /)
    REAL(C_DOUBLE), PARAMETER, DIMENSION(3) :: COSHADE_BALANCE_HI = (/ 0.1d0, 0.3d0, 0.5d0 /)
    INTEGER, PARAMETER, DIMENSION(3) :: COSHADE_N2_LO = (/ 1, 10, 50 /)
    INTEGER, PARAMETER, DIMENSION(3) :: COSHADE_N2_HI = (/ 5, 50, 200 /)
    INTEGER, PARAMETER, DIMENSION(3) :: COSHADE_LS_EVALS_FACTOR = (/ 100, 10, 1 /)
    INTEGER, PARAMETER :: COSHADE_POPULATION_FACTOR = 18
    ! Fraction of maxtime ONE worker generation (NP0 evaluations on one rank)
    ! may cost; the collective init of the same NP0 points, split over NPROC
    ! ranks, is then below this/NPROC without a rule of its
    ! own. Was 0.15 of the PARALLEL phase and let B1 run 31662
    ! points, 10 h per generation on a 3 h budget.
    REAL(C_DOUBLE), PARAMETER :: COSHADE_INIT_TIME_FRACTION = 0.10d0
    INTEGER, PARAMETER :: COSHADE_INIT_BLOCK = 10
    INTEGER, PARAMETER :: COSHADE_PROBE_POINTS = 10
    INTEGER, PARAMETER :: COSHADE_N_BOUND_RULES = 5

    TYPE :: coshade_settings
        INTEGER :: profile = 0
        INTEGER :: n2 = 0
        INTEGER :: n1 = 0
        INTEGER :: local_max_evals = 0
        INTEGER :: bound_rule = 1
        INTEGER :: solver_a = 0
        INTEGER :: solver_b = 0
        INTEGER :: config_id = 0
        REAL(C_DOUBLE) :: balance = 0.0d0
    END TYPE coshade_settings

CONTAINS

    SUBROUTINE coshade_draw_settings(exp1, nvar, idp, draw_counter, s)
        IMPLICIT NONE
        TYPE(C_PTR), INTENT(INOUT) :: exp1
        INTEGER, INTENT(IN) :: nvar, idp
        INTEGER, INTENT(INOUT) :: draw_counter
        TYPE(coshade_settings), INTENT(OUT) :: s
        INTEGER :: profile
        profile = rand_index(RETURN_RANDOM_NUMBER(exp1), 3)
        CALL coshade_draw_settings_profile(exp1, profile, nvar, s)
        draw_counter = draw_counter + 1
        s%config_id = idp * 1000000 + draw_counter
    END SUBROUTINE coshade_draw_settings

    SUBROUTINE coshade_draw_settings_profile(exp1, profile, nvar, s)
        IMPLICIT NONE
        TYPE(C_PTR), INTENT(INOUT) :: exp1
        INTEGER, INTENT(IN) :: profile, nvar
        TYPE(coshade_settings), INTENT(OUT) :: s

        s%profile = profile
        s%balance = COSHADE_BALANCE_LO(profile) + RETURN_RANDOM_NUMBER(exp1) * &
                    (COSHADE_BALANCE_HI(profile) - COSHADE_BALANCE_LO(profile))
        ! rand_index returns 1..span, as generate_settings_coshade did before.
        s%n2 = COSHADE_N2_LO(profile) + rand_index(RETURN_RANDOM_NUMBER(exp1), &
                    COSHADE_N2_HI(profile) - COSHADE_N2_LO(profile) + 1) - 1
        s%n1 = s%n2
        s%local_max_evals = COSHADE_LS_EVALS_FACTOR(profile) * nvar
        s%bound_rule = rand_index(RETURN_RANDOM_NUMBER(exp1), COSHADE_N_BOUND_RULES)

        ! The two arms are the two names of <local_solvers>, in the input's
        ! order, on every worker (the user's rule of 2026-09-29: the pair is
        ! chosen in the input, never drawn from a list written in the code).
        s%solver_a = COSHADE_ARM_FIRST
        s%solver_b = COSHADE_ARM_SECOND
        s%config_id = 0
    END SUBROUTINE coshade_draw_settings_profile

    SUBROUTINE coshade_settings_pack(s, accept, buf)
        IMPLICIT NONE
        TYPE(coshade_settings), INTENT(IN) :: s
        INTEGER, INTENT(IN) :: accept
        REAL(C_DOUBLE), DIMENSION(COSHADE_SETTINGS_LEN), INTENT(OUT) :: buf
        buf = 0.0d0
        buf(1) = s%balance
        buf(2) = REAL(s%n2, C_DOUBLE)
        buf(3) = REAL(s%n1, C_DOUBLE)
        buf(4) = REAL(s%local_max_evals, C_DOUBLE)
        buf(5) = REAL(s%bound_rule, C_DOUBLE)
        buf(6) = REAL(s%solver_a, C_DOUBLE)
        buf(7) = REAL(s%solver_b, C_DOUBLE)
        buf(8) = REAL(s%profile, C_DOUBLE)
        buf(9) = REAL(s%config_id, C_DOUBLE)
        buf(10) = REAL(accept, C_DOUBLE)
    END SUBROUTINE coshade_settings_pack

    SUBROUTINE coshade_settings_unpack(buf, s, accept)
        IMPLICIT NONE
        REAL(C_DOUBLE), DIMENSION(COSHADE_SETTINGS_LEN), INTENT(IN) :: buf
        TYPE(coshade_settings), INTENT(OUT) :: s
        INTEGER, INTENT(OUT) :: accept
        s%balance = buf(1)
        s%n2 = NINT(buf(2)); s%n1 = NINT(buf(3)); s%local_max_evals = NINT(buf(4))
        s%bound_rule = NINT(buf(5)); s%solver_a = NINT(buf(6)); s%solver_b = NINT(buf(7))
        s%profile = NINT(buf(8)); s%config_id = NINT(buf(9))
        accept = NINT(buf(10))
    END SUBROUTINE coshade_settings_unpack

    LOGICAL FUNCTION coshade_settings_equal(a, b)
        IMPLICIT NONE
        TYPE(coshade_settings), INTENT(IN) :: a, b
        coshade_settings_equal = (a%config_id .EQ. b%config_id)
    END FUNCTION coshade_settings_equal

    ! The name of arm `id` (1 or 2) of the pair the input gave in
    ! <local_solvers>. The settings message carries the position, not the
    ! name: every rank reads the same input, so the same position is the same
    ! solver everywhere, and nothing in COSHADE names a solver itself.
    FUNCTION coshade_solver_name(id, arm) RESULT(name)
        IMPLICIT NONE
        INTEGER, INTENT(IN) :: id
        CHARACTER(LEN=20, KIND=C_CHAR), DIMENSION(2), INTENT(IN) :: arm
        CHARACTER(LEN=20, KIND=C_CHAR) :: name
        if (id .EQ. COSHADE_ARM_FIRST .OR. id .EQ. COSHADE_ARM_SECOND) then
            name = arm(id)
        else
            name = 'unknown'
        end if
    END FUNCTION coshade_solver_name

END MODULE coshade_profiles
