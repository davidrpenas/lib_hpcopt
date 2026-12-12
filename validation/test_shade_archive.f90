! S4/S5/S8: the external archive of replaced parents, in both SHADE kernels.
!
! The archive feeds the second donor of current-to-pbest/1: draw_donors draws
! point2 over dim_refset + current_size_archive. So current_size_archive is not
! bookkeeping, it is the size of the choice set, and it has to be the number of
! columns the archive really has.
!
! It was not, in either kernel. The first insertion took the `else` branch of
! add_archive, which allocates one column and leaves the counter at 0; every
! later insertion incremented the counter BEFORE appending. The array therefore
! carried exactly one column more than the counter admitted -- a column no draw
! could ever reach -- and the growth guard let it reach size_archive + 1.
!
! MATLAB (eLSHADEplus.m:649-658) also keeps the archive duplicate-free
! (`unique(archive,'rows')`) and drops the surplus rows when the bound shrinks
! with the population; the Fortran inserted duplicates and clamped the counter
! while leaving the surplus columns allocated.
!
! The assertion that ties all of it together is one invariant:
!
!     current_size_archive == SIZE(archive,2)   after every operation
!
! add_archive and its helpers live inside modshade / modcoshade, whose module
! chain (scattersearchfunctions, localsolver, parallelscattersearchfunctions,
! MPI) cannot be linked into a unit test, so run_all_tests.sh extracts the
! routines VERBATIM into kernel_adapt.inc and compiles this program once per
! kernel -- the same trick test_solver_roulette.f90 uses for
! generate_settings_coshade. A copy of the routines would stay green while the
! shipped ones rotted.
PROGRAM test_shade_archive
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
  TYPE(C_PTR) :: exp1
  REAL(KIND=DP), DIMENSION(:), ALLOCATABLE :: e1, e2, e3, e4, ek
  INTEGER :: fails, nvar, k

  fails = 0
  exp1  = C_NULL_PTR
  nvar  = 2

  ALLOCATE(e1(nvar)); e1 = (/ 1.0d0, 1.0d0 /)
  ALLOCATE(e2(nvar)); e2 = (/ 2.0d0, 2.0d0 /)
  ALLOCATE(e3(nvar)); e3 = (/ 3.0d0, 3.0d0 /)
  ALLOCATE(e4(nvar)); e4 = (/ 4.0d0, 4.0d0 /)
  ALLOCATE(ek(nvar))

  ! A real adaptive state, then a three-slot archive: the bound is what is
  ! under test, not the value shade_derived_sizes gives it.
  CALL create_adapt_vars(adapt_st, 8)
  adapt_st%size_archive = 3
  adapt_st%current_size_archive = 0

  ! One insertion is one column, and the counter says so.
  CALL add_archive(adapt_st, exp1, e1, nvar)
  CALL check_size(1, 'after 1 insertion')

  ! Same individual again: unique(archive,'rows') -- nothing changes.
  CALL add_archive(adapt_st, exp1, e1, nvar)
  CALL check_size(1, 'after re-inserting a duplicate')

  CALL add_archive(adapt_st, exp1, e2, nvar)
  CALL check_size(2, 'after 2 distinct insertions')
  CALL add_archive(adapt_st, exp1, e3, nvar)
  CALL check_size(3, 'after 3 distinct insertions')

  ! A duplicate of a column that is not the last one.
  CALL add_archive(adapt_st, exp1, e2, nvar)
  CALL check_size(3, 'after re-inserting an interior duplicate')

  ! Full: the 4th individual replaces a slot, it does not add one.
  CALL add_archive(adapt_st, exp1, e4, nvar)
  CALL check_size(3, 'after the 4th insertion (bound = 3)')
  IF (.NOT. holds(e4)) THEN
     PRINT *, 'test_shade_archive['//KERNEL//']: the replacement did not store the new individual'
     fails = fails + 1
  END IF

  ! And it stays at the bound however many more arrive.
  DO k = 5, 40
     ek = (/ REAL(k,DP), REAL(k,DP) /)
     CALL add_archive(adapt_st, exp1, ek, nvar)
     CALL check_size(3, 'during a long run of insertions')
  END DO

  ! LPSR shrinks the bound: the surplus columns go with it.
  adapt_st%size_archive = 2
  CALL trim_archive(adapt_st)
  CALL check_size(2, 'after trimming the bound to 2')

  ! A bound of zero holds nothing and must not crash.
  adapt_st%size_archive = 0
  CALL trim_archive(adapt_st)
  CALL check_size(0, 'after trimming the bound to 0')
  CALL add_archive(adapt_st, exp1, e1, nvar)
  CALL check_size(0, 'after inserting into a zero-sized archive')

  ! WHICH columns a trim keeps. Filling an empty archive below its bound never
  ! draws, so the four insertions land in order and the columns are known:
  ! e1 e2 e3 e4. Trimming to 2 keeps the LOWEST-NUMBERED ones -- the documented
  ! divergence from MATLAB, which keeps a random subset -- so the survivors are
  ! e1 and e2, in that order. Without this the trim could drop the wrong end, or
  ! reorder what it keeps, and every size assertion above would still pass.
  adapt_st%size_archive = 4
  CALL add_archive(adapt_st, exp1, e1, nvar)
  CALL add_archive(adapt_st, exp1, e2, nvar)
  CALL add_archive(adapt_st, exp1, e3, nvar)
  CALL add_archive(adapt_st, exp1, e4, nvar)
  CALL check_size(4, 'after filling a 4-slot archive in order')
  CALL check_column(1, e1, 'before the trim, column 1 is the first insertion')
  CALL check_column(4, e4, 'before the trim, column 4 is the fourth')

  adapt_st%size_archive = 2
  CALL trim_archive(adapt_st)
  CALL check_size(2, 'after trimming the filled archive to 2')
  CALL check_column(1, e1, 'the trim keeps column 1')
  CALL check_column(2, e2, 'and column 2, in the same order')

  ! Back to an empty archive for the release check below.
  adapt_st%size_archive = 0
  CALL trim_archive(adapt_st)
  CALL check_size(0, 'and trimming to 0 again empties it')

  ! The release point: nothing of the adaptive state survives it.
  adapt_st%size_archive = 3
  CALL add_archive(adapt_st, exp1, e1, nvar)
  CALL destroy_adapt_vars(adapt_st)
  CALL check_freed('archive',       ALLOCATED(adapt_st%archive))
  CALL check_freed('memory_cr',     ALLOCATED(adapt_st%memory_cr))
  CALL check_freed('memory_f',      ALLOCATED(adapt_st%memory_f))
  CALL check_freed('cr_list',       ALLOCATED(adapt_st%cr_list))
  CALL check_freed('f_list',        ALLOCATED(adapt_st%f_list))
  CALL check_freed('weight_vector', ALLOCATED(adapt_st%weight_vector))
  CALL check_freed('success_cr',    ALLOCATED(adapt_st%success_cr))
  CALL check_freed('success_f',     ALLOCATED(adapt_st%success_f))

  IF (fails .GT. 0) THEN
     PRINT *, 'test_shade_archive['//KERNEL//']: FAILED', fails
     STOP 1
  END IF
  PRINT *, 'test_shade_archive['//KERNEL//']: PASSED (0 failures)'

CONTAINS

  ! The invariant: the counter and the array agree, and neither passes the bound.
  SUBROUTINE check_size(expected, label)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: expected
    CHARACTER(LEN=*), INTENT(IN) :: label
    INTEGER :: ncols

    ncols = 0
    IF (ALLOCATED(adapt_st%archive)) ncols = SIZE(adapt_st%archive, 2)

    IF (adapt_st%current_size_archive .NE. expected) THEN
       PRINT *, 'test_shade_archive['//KERNEL//']: ', label, ': current_size_archive', &
                adapt_st%current_size_archive, 'expected', expected
       fails = fails + 1
    END IF
    IF (ncols .NE. expected) THEN
       PRINT *, 'test_shade_archive['//KERNEL//']: ', label, ': SIZE(archive,2)', ncols, &
                'expected', expected
       fails = fails + 1
    END IF
    IF (ncols .GT. adapt_st%size_archive) THEN
       PRINT *, 'test_shade_archive['//KERNEL//']: ', label, ': SIZE(archive,2)', ncols, &
                'is past the bound', adapt_st%size_archive
       fails = fails + 1
    END IF
  END SUBROUTINE check_size

  ! One named column, coordinate by coordinate.
  SUBROUTINE check_column(col, v, label)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: col
    REAL(KIND=DP), DIMENSION(:), INTENT(IN) :: v
    CHARACTER(LEN=*), INTENT(IN) :: label
    IF (.NOT. ALLOCATED(adapt_st%archive)) THEN
       PRINT *, 'test_shade_archive['//KERNEL//']: ', label, ': the archive is not allocated'
       fails = fails + 1
       RETURN
    END IF
    IF (SIZE(adapt_st%archive,2) .LT. col) THEN
       PRINT *, 'test_shade_archive['//KERNEL//']: ', label, ': no column', col
       fails = fails + 1
       RETURN
    END IF
    IF (.NOT. ALL(adapt_st%archive(:,col) .EQ. v)) THEN
       PRINT *, 'test_shade_archive['//KERNEL//']: ', label, ': column', col, 'holds', &
                adapt_st%archive(:,col), 'expected', v
       fails = fails + 1
    END IF
  END SUBROUTINE check_column

  LOGICAL FUNCTION holds(v)
    IMPLICIT NONE
    REAL(KIND=DP), DIMENSION(:), INTENT(IN) :: v
    INTEGER :: c
    holds = .FALSE.
    IF (.NOT. ALLOCATED(adapt_st%archive)) RETURN
    DO c = 1, adapt_st%current_size_archive
       IF (ALL(adapt_st%archive(:,c) .EQ. v)) holds = .TRUE.
    END DO
  END FUNCTION holds

  SUBROUTINE check_freed(name, still_there)
    IMPLICIT NONE
    CHARACTER(LEN=*), INTENT(IN) :: name
    LOGICAL, INTENT(IN) :: still_there
    IF (still_there) THEN
       PRINT *, 'test_shade_archive['//KERNEL//']: destroy_adapt_vars left ', name, ' allocated'
       fails = fails + 1
    END IF
  END SUBROUTINE check_freed

  INCLUDE 'kernel_adapt.inc'

END PROGRAM test_shade_archive
