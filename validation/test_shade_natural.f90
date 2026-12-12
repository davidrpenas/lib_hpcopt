! validation/test_shade_natural.f90 -- block 1na, compiled once per kernel.
! current-to-pbest/1 is affine in the points: x_i + F(x_pb - x_i) + F(x_p1 - x_p2).
! On a population where every member satisfies x2 = x1 + 10, a child built in
! natural coordinates satisfies it too, whatever donors the RNG picks; a child
! built in the log box does not (log(x + 10) is not affine in log x). With CR = 1
! every coordinate takes the mutation, and the box [1, 1000] is wide enough that
! no bound rule fires. combine_shade, calc_CR_F and create_adapt_vars come from
! the kernel VERBATIM (kernel_combine.inc), as in block 1c. shade_archive_case
! does the same with the archive of replaced parents in play.
MODULE tshn
    USE iso_c_binding
    USE scattersearchtypes
    USE common_functions
    IMPLICIT NONE
CONTAINS
#include "kernel_combine.inc"

    SUBROUTINE shade_natural_case(exp1, fails) BIND(C, NAME='shade_natural_case')
        TYPE(C_PTR), INTENT(INOUT) :: exp1
        INTEGER(C_INT), INTENT(OUT) :: fails
        TYPE(opts) :: opts1
        TYPE(algorithm_common_vars) :: common_vars
        TYPE(populations) :: pop
        TYPE(adapt_shade) :: adapt_st
        TYPE(problem) :: problem1
        REAL(C_DOUBLE), DIMENSION(:,:), ALLOCATABLE :: new_comb
        REAL(C_DOUBLE) :: worst
        INTEGER :: i, np, state

        np = 8
        fails = 0
        common_vars%nvar = 2
        opts1%globaloptions%dim_refset = np
        ALLOCATE(problem1%XL(2), problem1%XU(2))
        problem1%XL = (/ 1.0d0, 1.0d0 /)
        problem1%XU = (/ 1000.0d0, 1000.0d0 /)
        ALLOCATE(pop%refset%x(2, np))
        DO i = 1, np
            pop%refset%x(1, i) = 102.0d0 + 6.0d0 * (i - 1)
            pop%refset%x(2, i) = pop%refset%x(1, i) + 10.0d0
        END DO
        CALL create_adapt_vars(adapt_st, np)
        adapt_st%memory_cr = 1.0d0
        adapt_st%memory_f  = 0.5d0
        adapt_st%current_size_archive = 0
        state = 2
#ifdef KERNEL_COSHADE
        CALL combine_shade(exp1, opts1, common_vars, pop, new_comb, adapt_st, problem1%XL, problem1%XU, &
                           state, BOUND_RULE_MIDPOINT)
#else
        CALL combine_shade(exp1, opts1, common_vars, pop, new_comb, adapt_st, problem1%XL, problem1%XU, state)
#endif
        worst = 0.0d0
        DO i = 1, np
            worst = MAX(worst, ABS(new_comb(2, i) - new_comb(1, i) - 10.0d0))
            IF (.NOT. (ALL(new_comb(:, i) .GE. 1.0d0) .AND. ALL(new_comb(:, i) .LE. 1000.0d0))) THEN
                PRINT *, 'FAIL: child', i, 'outside [1, 1000]:', new_comb(:, i)
                fails = fails + 1
            END IF
        END DO
        IF (worst .GT. 1.0d-9) THEN
            PRINT '(A,ES10.3,A)', 'FAIL: the children break x2 = x1 + 10 by up to ', worst, &
                ' -- the mutation is not done in natural coordinates'
            fails = fails + 1
        END IF
    END SUBROUTINE shade_natural_case

    ! THE ARCHIVE IS NATURAL TOO. The second donor of current-to-pbest/1 comes
    ! from the population or from the archive of replaced parents, and both hold
    ! the problem's own points. Three variables: x2 = x1 + 10 on every member and
    ! every archived point, and x3 tags where the second donor came from -- 500
    ! in the population, 400 in the archive -- so with F = 0.5 a child has
    ! x3 = 500 when its second donor was a member and 550 when it was archived.
    ! An archive read in another space than the population breaks one of the
    ! two (independent review, 2026-10-19: the first case runs with an empty
    ! archive). The bounds are plain arrays: combine_shade only reads them.
    SUBROUTINE shade_archive_case(exp1, fails) BIND(C, NAME='shade_archive_case')
        TYPE(C_PTR), INTENT(INOUT) :: exp1
        INTEGER(C_INT), INTENT(OUT) :: fails
        TYPE(opts) :: opts1
        TYPE(algorithm_common_vars) :: common_vars
        TYPE(populations) :: pop
        TYPE(adapt_shade) :: adapt_st
        REAL(C_DOUBLE), DIMENSION(:,:), ALLOCATABLE :: new_comb
        REAL(C_DOUBLE) :: lo(3), hi(3), worst
        INTEGER :: i, k, np, na, state, from_archive

        np = 8
        fails = 0
        common_vars%nvar = 3
        opts1%globaloptions%dim_refset = np
        lo = 1.0d0
        hi = 1000.0d0
        ALLOCATE(pop%refset%x(3, np))
        DO i = 1, np
            pop%refset%x(1, i) = 102.0d0 + 6.0d0 * (i - 1)
            pop%refset%x(2, i) = pop%refset%x(1, i) + 10.0d0
            pop%refset%x(3, i) = 500.0d0
        END DO
        CALL create_adapt_vars(adapt_st, np)
        adapt_st%memory_cr = 1.0d0
        adapt_st%memory_f  = 0.5d0
        ! As full as eLSHADE+ lets it get for NP = 8.
        na = adapt_st%size_archive
        IF (na .LT. 1) THEN
            PRINT '(A,I0)', 'FAIL: archive case: no archive for NP = 8, size_archive = ', na
            fails = 1
            RETURN
        END IF
        ALLOCATE(adapt_st%archive(3, na))
        DO k = 1, na
            adapt_st%archive(1, k) = 130.0d0 + 3.0d0 * (k - 1)
            adapt_st%archive(2, k) = adapt_st%archive(1, k) + 10.0d0
            adapt_st%archive(3, k) = 400.0d0
        END DO
        adapt_st%current_size_archive = na
        state = 2
#ifdef KERNEL_COSHADE
        CALL combine_shade(exp1, opts1, common_vars, pop, new_comb, adapt_st, lo, hi, &
                           state, BOUND_RULE_MIDPOINT)
#else
        CALL combine_shade(exp1, opts1, common_vars, pop, new_comb, adapt_st, lo, hi, state)
#endif
        worst = 0.0d0
        from_archive = 0
        DO i = 1, np
            worst = MAX(worst, ABS(new_comb(2, i) - new_comb(1, i) - 10.0d0))
            IF (new_comb(3, i) .EQ. 550.0d0) THEN
                from_archive = from_archive + 1
            ELSE IF (new_comb(3, i) .NE. 500.0d0) THEN
                PRINT '(A,I0,A,ES23.15,A)', 'FAIL: archive case: child ', i, ' has x3 = ', new_comb(3, i), &
                    ', neither 500 (a member as second donor) nor 550 (an archived one)'
                fails = fails + 1
            END IF
            IF (.NOT. (ALL(new_comb(:, i) .GE. 1.0d0) .AND. ALL(new_comb(:, i) .LE. 1000.0d0))) THEN
                PRINT *, 'FAIL: archive case: child', i, 'outside [1, 1000]:', new_comb(:, i)
                fails = fails + 1
            END IF
        END DO
        IF (worst .GT. 1.0d-9) THEN
            PRINT '(A,ES10.3,A)', 'FAIL: archive case: the children break x2 = x1 + 10 by up to ', worst, &
                ' -- the archive is not read in natural coordinates'
            fails = fails + 1
        END IF
        IF (from_archive .EQ. 0) THEN
            PRINT '(A)', 'FAIL: archive case: no child took its second donor from the archive'
            fails = fails + 1
        END IF
    END SUBROUTINE shade_archive_case
END MODULE tshn
