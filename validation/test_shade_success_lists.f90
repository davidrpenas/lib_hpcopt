! The success lists of ONE generation: weight_vector, success_cr, success_f.
!
! uptade_adaptive_scheme averages them into the memories MF and MCR with a
! weighted Lehmer mean, so every entry in them is a vote on which CR and F the
! next generation draws. coshade.f90's create_adapt_vars pre-allocated all three
! with H = size_memory_adapt slots and apply_update_solution_adapt then APPENDED
! the real successes behind them: H uninitialised entries, with uninitialised
! weights, averaged into the adaptation of the first generation. shade.f90 never
! allocated them -- the two kernels disagreed -- so the shade run of this test is
! the regression guard and the coshade run is the fix.
!
! The test drives the real routines: create_adapt_vars, then
! apply_update_solution_adapt over a refset where exactly k members improved, so
! it is the shipped append site that is measured, not a copy of it. As in
! test_shade_archive.f90, run_all_tests.sh extracts the routines verbatim into
! kernel_adapt.inc and compiles this program once per kernel.
PROGRAM test_shade_success_lists
  USE common_functions
  USE iso_c_binding
  IMPLICIT NONE
  INTEGER, PARAMETER :: DP = SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)
#ifdef KERNEL_COSHADE
  CHARACTER(LEN=*), PARAMETER :: KERNEL = 'coshade'
#else
  CHARACTER(LEN=*), PARAMETER :: KERNEL = 'shade'
#endif
  TYPE(adapt_shade) :: adapt_st
  TYPE(Refsettype)  :: refset, candidateset
  TYPE(algorithm_common_vars) :: common_vars
  INTEGER, DIMENSION(:), ALLOCATABLE :: members_to_update
  TYPE(C_PTR) :: exp1
  INTEGER :: fails, nvar, np, i, j

  fails = 0
  exp1  = C_NULL_PTR
  nvar  = 2
  np    = 8
  common_vars%nvar   = nvar
  common_vars%nconst = 0

  CALL create_adapt_vars(adapt_st, np)

  ! A generation starts with no successes recorded at all.
  CALL check_len(0, 'after create_adapt_vars')

  ALLOCATE(refset%x(nvar,np), refset%f(np), refset%fpen(np), refset%penalty(np))
  ALLOCATE(candidateset%x(nvar,np), candidateset%f(np), candidateset%fpen(np), &
           candidateset%penalty(np))
  DO i = 1, np
     DO j = 1, nvar
        refset%x(j,i)       = REAL(i,DP) + 0.01d0 * REAL(j,DP)
        candidateset%x(j,i) = REAL(i,DP) + 0.50d0 + 0.01d0 * REAL(j,DP)
     END DO
     refset%f(i)             = REAL(10*i,DP)
     refset%fpen(i)          = REAL(10*i,DP)
     refset%penalty(i)       = 0.0d0
     ! Every candidate improves its parent by exactly 1, so the weight of a
     ! success is known and the list contents can be checked, not just counted.
     candidateset%f(i)       = REAL(10*i,DP) - 1.0d0
     candidateset%fpen(i)    = REAL(10*i,DP) - 1.0d0
     candidateset%penalty(i) = 0.0d0
     adapt_st%cr_list(i)     = 0.1d0 * REAL(i,DP)
     adapt_st%f_list(i)      = 0.2d0 * REAL(i,DP)
  END DO

  ! Generation 1: two members improved.
  ALLOCATE(members_to_update(2))
  members_to_update = (/ 2, 5 /)
  CALL one_generation()
  CALL check_len(2, 'after a generation with 2 successes')
  CALL check_entry(1, adapt_st%cr_list(2), adapt_st%f_list(2), 'success 1')
  CALL check_entry(2, adapt_st%cr_list(5), adapt_st%f_list(5), 'success 2')
  ! The two replaced parents went into the archive, one column each.
  IF (adapt_st%current_size_archive .NE. 2) THEN
     PRINT *, 'test_shade_success_lists['//KERNEL//']: archive holds', &
              adapt_st%current_size_archive, 'parents, expected 2'
     fails = fails + 1
  END IF
  DEALLOCATE(members_to_update)

  ! uptade_adaptive_scheme consumed them: the next generation starts empty.
  CALL reset_success_lists(adapt_st)
  CALL check_len(0, 'after reset_success_lists')

  ! Generation 2: one member improved. One entry, not three.
  ALLOCATE(members_to_update(1))
  members_to_update = (/ 3 /)
  CALL one_generation()
  CALL check_len(1, 'after a generation with 1 success')
  CALL check_entry(1, adapt_st%cr_list(3), adapt_st%f_list(3), 'success 1 of generation 2')
  DEALLOCATE(members_to_update)

  CALL destroy_adapt_vars(adapt_st)
  IF (ALLOCATED(adapt_st%success_cr) .OR. ALLOCATED(adapt_st%success_f) .OR. &
      ALLOCATED(adapt_st%weight_vector)) THEN
     PRINT *, 'test_shade_success_lists['//KERNEL//']: destroy_adapt_vars left a success list allocated'
     fails = fails + 1
  END IF

  IF (fails .GT. 0) THEN
     PRINT *, 'test_shade_success_lists['//KERNEL//']: FAILED', fails
     STOP 1
  END IF
  PRINT *, 'test_shade_success_lists['//KERNEL//']: PASSED (0 failures)'

CONTAINS

  SUBROUTINE one_generation()
    IMPLICIT NONE
#ifdef KERNEL_COSHADE
    CALL apply_update_solution_adapt(exp1, members_to_update, refset, candidateset, &
                                     adapt_st, common_vars)
#else
    CALL apply_update_solution_adapt(exp1, members_to_update, refset, candidateset, &
                                     adapt_st, nvar)
#endif
  END SUBROUTINE one_generation

  ! An unallocated list counts as zero entries, and SIZE() is never evaluated
  ! on one: that is undefined, and -fcheck traps it.
  SUBROUTINE check_len(expected, label)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: expected
    CHARACTER(LEN=*), INTENT(IN) :: label
    INTEGER :: n1, n2, n3
    n1 = 0 ; n2 = 0 ; n3 = 0
    IF (ALLOCATED(adapt_st%weight_vector)) n1 = SIZE(adapt_st%weight_vector)
    IF (ALLOCATED(adapt_st%success_cr))    n2 = SIZE(adapt_st%success_cr)
    IF (ALLOCATED(adapt_st%success_f))     n3 = SIZE(adapt_st%success_f)
    CALL one_len('weight_vector', n1, expected, label)
    CALL one_len('success_cr',    n2, expected, label)
    CALL one_len('success_f',     n3, expected, label)
  END SUBROUTINE check_len

  SUBROUTINE one_len(name, have, expected, label)
    IMPLICIT NONE
    CHARACTER(LEN=*), INTENT(IN) :: name, label
    INTEGER, INTENT(IN) :: have, expected
    IF (have .NE. expected) THEN
       PRINT *, 'test_shade_success_lists['//KERNEL//']: ', label, ': ', name, ' has', have, &
                'entries, expected', expected
       fails = fails + 1
    END IF
  END SUBROUTINE one_len

  ! Entry k must be the success it claims to be: the CR and F that member drew,
  ! and the improvement it earned as its weight.
  SUBROUTINE check_entry(k, cr, f, label)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: k
    REAL(KIND=DP), INTENT(IN) :: cr, f
    CHARACTER(LEN=*), INTENT(IN) :: label
    IF (.NOT. ALLOCATED(adapt_st%success_cr)) RETURN
    IF (SIZE(adapt_st%success_cr) .LT. k) RETURN
    IF (adapt_st%success_cr(k) .NE. cr) THEN
       PRINT *, 'test_shade_success_lists['//KERNEL//']: ', label, ': success_cr', &
                adapt_st%success_cr(k), 'expected', cr
       fails = fails + 1
    END IF
    IF (adapt_st%success_f(k) .NE. f) THEN
       PRINT *, 'test_shade_success_lists['//KERNEL//']: ', label, ': success_f', &
                adapt_st%success_f(k), 'expected', f
       fails = fails + 1
    END IF
    IF (adapt_st%weight_vector(k) .NE. 1.0d0) THEN
       PRINT *, 'test_shade_success_lists['//KERNEL//']: ', label, ': weight', &
                adapt_st%weight_vector(k), 'expected 1.0 (the improvement)'
       fails = fails + 1
    END IF
  END SUBROUTINE check_entry

  INCLUDE 'kernel_adapt.inc'

END PROGRAM test_shade_success_lists
