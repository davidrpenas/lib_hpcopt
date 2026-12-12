! Layer 1: an ALLOCATED F0 of length zero is not an F0.
!
! problem_specifications builds problem1%F0 from the init points the input
! supplied, and only from the ones whose cost it supplied too:
!
!     ALLOCATE(problem1%F0(counter-1))     ! scattersearchfunctions.f90:93
!
! where counter has advanced once per point with FF0(ii) /= MAX_DBL. A <point>
! written without its fx attribute gets DBL_MAX from extract_atribute_multi
! (input_module.c:388), so an input whose points are all like that -- and every
! shipped one is, inputs/TEMPLATE_MINLP_CONSTRAINTS_EXAMPLE.xml included --
! leaves F0 allocated with length ZERO.
!
! initbestvars then asked only `if (ALLOCATED(problem1%F0))`, which is .TRUE.
! for a zero-length array. minloc of an empty array is 0 by the standard, so
!
!     iii = 0
!     xbest = problem1%X0(:,iii)
!
! read one whole column BEFORE X0. On the heap that column is the XX0 block
! problem_specifications deallocates at line 109, which is how AddressSanitizer
! reported it during task 6.6 (2026-09-14): heap-use-after-free at
! scattersearchfunctions.f90:3061, freed at :109, allocated at :79. Both
! constraints routes of the sequential ASan campaign died there in under a
! second, so the ScatterSearch/misqp path had never run to completion under
! ASan at all.
!
! This file compiles the REAL initbestvars -- run_all_tests.sh extracts it
! verbatim from scattersearchfunctions.f90 into initbestvars.inc and the module
! below includes it -- with -fcheck=bounds, so the unfixed subroutine fails
! loudly on case 1 instead of quietly reading the wrong memory.
!
!   run_all_tests.sh, block 1c

MODULE initbestvars_under_test
    USE scattersearchtypes
    IMPLICIT NONE
CONTAINS
    INCLUDE 'initbestvars.inc'
END MODULE initbestvars_under_test


PROGRAM test_initbestvars
    USE scattersearchtypes
    USE initbestvars_under_test
    IMPLICIT NONE
    INTEGER, PARAMETER :: DPT = SELECTED_REAL_KIND(P=PRECISION_D, R=RANGE_D)
    INTEGER, PARAMETER :: NVAR = 4
    TYPE(problem) :: prob
    REAL(KIND=DPT), DIMENSION(:), ALLOCATABLE :: xbest, fbest
    INTEGER :: fails, i

    fails = 0

    ! ------------------------------------------------------------------
    ! Case 1. The MINLP template: one init point, no fx for it, so F0 is
    ! allocated with length zero. Nothing may be read out of X0.
    ! ------------------------------------------------------------------
    CALL fresh_problem(prob)
    ALLOCATE(prob%F0(0))
    CALL initbestvars(prob, xbest, fbest, NVAR)
    IF (.NOT. ALLOCATED(fbest) .OR. .NOT. ALLOCATED(xbest)) THEN
        PRINT *, "FAIL case 1: initbestvars left xbest/fbest unallocated"
        fails = fails + 1
    ELSE
        IF (fbest(1) /= INFINITE) THEN
            PRINT *, "FAIL case 1: fbest is", fbest(1), "and not INFINITE"
            fails = fails + 1
        END IF
        DO i = 1, NVAR
            IF (xbest(i) /= INFINITE) THEN
                PRINT *, "FAIL case 1: xbest(", i, ") is", xbest(i), &
                         "-- an empty F0 must not select a column of X0"
                fails = fails + 1
            END IF
        END DO
    END IF
    CALL drop(prob, xbest, fbest)

    ! ------------------------------------------------------------------
    ! Case 2. The case that always worked, and still has to: two init points
    ! with costs, the cheaper one wins and brings its own column of X0.
    ! ------------------------------------------------------------------
    CALL fresh_problem(prob)
    ALLOCATE(prob%F0(2))
    prob%F0(1) = 5.0_DPT
    prob%F0(2) = 2.0_DPT
    CALL initbestvars(prob, xbest, fbest, NVAR)
    IF (fbest(1) /= 2.0_DPT) THEN
        PRINT *, "FAIL case 2: fbest is", fbest(1), "and not 2.0"
        fails = fails + 1
    END IF
    DO i = 1, NVAR
        IF (xbest(i) /= prob%X0(i,2)) THEN
            PRINT *, "FAIL case 2: xbest(", i, ") is", xbest(i), &
                     "and not X0(", i, ",2) =", prob%X0(i,2)
            fails = fails + 1
        END IF
    END DO
    CALL drop(prob, xbest, fbest)

    ! ------------------------------------------------------------------
    ! Case 3. No init points at all: F0 never allocated. The branch that
    ! already existed for this one must keep behaving the same way, so that
    ! the guard added for case 1 is a widening and not a change.
    ! ------------------------------------------------------------------
    CALL fresh_problem(prob)
    CALL initbestvars(prob, xbest, fbest, NVAR)
    IF (fbest(1) /= INFINITE) THEN
        PRINT *, "FAIL case 3: fbest is", fbest(1), "and not INFINITE"
        fails = fails + 1
    END IF
    DO i = 1, NVAR
        IF (xbest(i) /= INFINITE) THEN
            PRINT *, "FAIL case 3: xbest(", i, ") is", xbest(i), &
                     "and not INFINITE"
            fails = fails + 1
        END IF
    END DO
    CALL drop(prob, xbest, fbest)

    IF (fails == 0) THEN
        PRINT *, "PASS: initbestvars, an empty F0 does not index X0"
        STOP 0
    ELSE
        PRINT *, "FAILURES:", fails
        STOP 1
    END IF

CONTAINS

    ! X0 always holds two real columns with values nothing else in this file
    ! produces, so that a read of the wrong column is visible rather than
    ! plausible.
    SUBROUTINE fresh_problem(p)
        TYPE(problem), INTENT(INOUT) :: p
        INTEGER :: j, k
        IF (ALLOCATED(p%X0)) DEALLOCATE(p%X0)
        IF (ALLOCATED(p%F0)) DEALLOCATE(p%F0)
        ALLOCATE(p%X0(NVAR, 2))
        DO k = 1, 2
            DO j = 1, NVAR
                p%X0(j,k) = 100.0_DPT * REAL(k, DPT) + REAL(j, DPT)
            END DO
        END DO
    END SUBROUTINE fresh_problem

    SUBROUTINE drop(p, xb, fb)
        TYPE(problem), INTENT(INOUT) :: p
        REAL(KIND=DPT), DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: xb, fb
        IF (ALLOCATED(p%X0)) DEALLOCATE(p%X0)
        IF (ALLOCATED(p%F0)) DEALLOCATE(p%F0)
        IF (ALLOCATED(xb)) DEALLOCATE(xb)
        IF (ALLOCATED(fb)) DEALLOCATE(fb)
    END SUBROUTINE drop

END PROGRAM test_initbestvars
