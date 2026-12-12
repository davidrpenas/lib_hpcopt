! Layer 1c: the DE trial vector combine_differential_evolution builds
! (scattersearchfunctions.f90, called from sacde.f90 and hyper.f90).
!
! The subroutine under test is EXTRACTED VERBATIM from the shipped source by
! run_all_tests.sh, together with check_vector_in_hyper_bounds, for the reason
! finalize_algorithm and generate_settings_coshade are: its module chain cannot
! be linked into a unit test, and a copy of the kernel would stay green while
! the shipped one rotted.
!
! WHAT WAS WRONG (task 6.2, finding 2). The j loop wrote new_comb ONLY where the
! crossover draw came out below cr_de and there was no ELSE, so every other
! component of every trial vector held whatever the fresh ALLOCATE found in
! memory -- and the run evaluated them. There was no j_rand, so a trial vector
! could be a bit-for-bit copy of its parent. The result was never brought back
! into the box although the mutation leaves it by construction. And an
! unrecognised <mutation_de> -- '' is a value the slave adaptation writes --
! matched none of the three strategy tests and wrote nothing at all.
!
! The assertions below are therefore about WHERE EVERY COMPONENT CAME FROM.
! Post-fix each one is either the parent or the mutant and nothing else; before
! the fix most of them came from neither.
!
! The RNG is the scripted LCG of test_donor_stubs.c, so the donor rejection
! loops terminate and the run is reproducible. The test never predicts WHICH
! component j_rand picked -- that would pin the draw order -- only how many
! components may differ from the parent, which is the contract.
PROGRAM test_de_crossover
  USE scattersearchtypes
  USE common_functions
  USE iso_c_binding
  IMPLICIT NONE
  INTEGER, PARAMETER :: DP = SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)
  INTEGER, PARAMETER :: NV = 4, NR = 6
  INTEGER :: failures

  ! The scripted RNG's draw count (test_donor_stubs.c).
  INTERFACE
     INTEGER(C_LONG_LONG) FUNCTION donor_stub_calls() BIND(C, name='donor_stub_calls_')
       IMPORT :: C_LONG_LONG
     END FUNCTION donor_stub_calls
  END INTERFACE

  failures = 0

  CALL case_parent_elsewhere()
  CALL case_every_component_mutates()
  CALL case_unknown_strategy()
  CALL case_back_in_the_box()
  CALL case_rows_are_nvar()
  CALL case_small_populations()

  IF (failures .GT. 0) THEN
     PRINT *, 'test_de_crossover: FAILED', failures
     STOP 1
  END IF
  PRINT *, 'test_de_crossover: PASSED (0 failures)'

CONTAINS

  ! One population, one options block, one box. nvar = NV, dim_refset = NR.
  ! refset%x(j,i) = 10*i + j: every column distinct, every entry non-zero, so a
  ! component that was never written (0.0, or anything the allocator left) can
  ! be told from a component that was copied from the parent.
  SUBROUTINE build(pop, opts1, problem1, common_vars, bestx, lo, hi, nrand)
    TYPE(populations), INTENT(INOUT) :: pop
    TYPE(opts), INTENT(INOUT) :: opts1
    TYPE(problem), INTENT(INOUT) :: problem1
    TYPE(algorithm_common_vars), INTENT(INOUT) :: common_vars
    REAL(KIND=DP), DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: bestx
    REAL(KIND=DP), INTENT(IN) :: lo, hi
    INTEGER, INTENT(IN) :: nrand
    INTEGER :: i, j

    common_vars%nvar  = NV
    common_vars%nrand = nrand

    IF (ALLOCATED(pop%refset%x)) DEALLOCATE(pop%refset%x)
    ALLOCATE(pop%refset%x(NV, NR))
    DO i = 1, NR
       DO j = 1, NV
          pop%refset%x(j,i) = REAL(10*i + j, KIND=DP)
       END DO
    END DO

    IF (ALLOCATED(bestx)) DEALLOCATE(bestx)
    ALLOCATE(bestx(NV))
    ! Away from every refset column, so a mutant can never be mistaken for a
    ! parent by coincidence.
    bestx = REAL(-1000.0d0, KIND=DP)

    IF (ALLOCATED(problem1%XL)) DEALLOCATE(problem1%XL)
    IF (ALLOCATED(problem1%XU)) DEALLOCATE(problem1%XU)
    ALLOCATE(problem1%XL(NV))
    ALLOCATE(problem1%XU(NV))
    problem1%XL = lo
    problem1%XU = hi

    opts1%globaloptions%dim_refset = NR
    opts1%globaloptions%f_de  = REAL(0.5d0, KIND=DP)
    opts1%globaloptions%cr_de = REAL(0.0d0, KIND=DP)
    opts1%globaloptions%mutation_de = 'best/1'
    ! 0.0: check_vector_in_hyper_bounds resets a violating component whenever
    ! its draw is GREATER than prob_bound, and the draws are in [0,1), so every
    ! violation is reset. That makes the box assertion deterministic.
    opts1%useroptions%prob_bound = REAL(0.0d0, KIND=DP)
  END SUBROUTINE build

  ! How many components of column i differ from the parent column i.
  INTEGER FUNCTION differing(new_comb, pop, i)
    REAL(KIND=DP), DIMENSION(:,:), ALLOCATABLE, INTENT(IN) :: new_comb
    TYPE(populations), INTENT(IN) :: pop
    INTEGER, INTENT(IN) :: i
    INTEGER :: j
    differing = 0
    DO j = 1, NV
       IF (new_comb(j,i) .NE. pop%refset%x(j,i)) differing = differing + 1
    END DO
  END FUNCTION differing

  ! cr_de = 0: the crossover draw never succeeds, so j_rand alone takes the
  ! mutant and every other component is the PARENT. Exactly one per column --
  ! not zero (there would be no mutation at all) and not four (which is what
  ! uninitialised memory scored).
  SUBROUTINE case_parent_elsewhere()
    TYPE(populations) :: pop
    TYPE(opts) :: opts1
    TYPE(problem) :: problem1
    TYPE(algorithm_common_vars) :: common_vars
    TYPE(C_PTR) :: exp1
    REAL(KIND=DP), DIMENSION(:,:), ALLOCATABLE :: new_comb
    REAL(KIND=DP), DIMENSION(:), ALLOCATABLE :: bestx
    INTEGER :: i, bad

    exp1 = C_NULL_PTR
    CALL build(pop, opts1, problem1, common_vars, bestx, &
               REAL(-1.0d6, KIND=DP), REAL(1.0d6, KIND=DP), NV)
    CALL combine_differential_evolution(exp1, opts1, problem1, common_vars, &
                                        pop, new_comb, bestx)
    bad = 0
    DO i = 1, NR
       IF (differing(new_comb, pop, i) .NE. 1) bad = bad + 1
    END DO
    CALL check(bad .EQ. 0, &
        'cr_de=0: every column is its parent except the one j_rand component')
    DEALLOCATE(new_comb)
  END SUBROUTINE case_parent_elsewhere

  ! cr_de = 1: every draw succeeds, so every component is the mutant. bestx is
  ! 1000 away from every refset entry and f_de is 0.5, so no mutant can land on
  ! its parent by accident.
  SUBROUTINE case_every_component_mutates()
    TYPE(populations) :: pop
    TYPE(opts) :: opts1
    TYPE(problem) :: problem1
    TYPE(algorithm_common_vars) :: common_vars
    TYPE(C_PTR) :: exp1
    REAL(KIND=DP), DIMENSION(:,:), ALLOCATABLE :: new_comb
    REAL(KIND=DP), DIMENSION(:), ALLOCATABLE :: bestx
    INTEGER :: i, bad

    exp1 = C_NULL_PTR
    CALL build(pop, opts1, problem1, common_vars, bestx, &
               REAL(-1.0d6, KIND=DP), REAL(1.0d6, KIND=DP), NV)
    opts1%globaloptions%cr_de = REAL(1.0d0, KIND=DP)
    CALL combine_differential_evolution(exp1, opts1, problem1, common_vars, &
                                        pop, new_comb, bestx)
    bad = 0
    DO i = 1, NR
       IF (differing(new_comb, pop, i) .NE. NV) bad = bad + 1
    END DO
    CALL check(bad .EQ. 0, 'cr_de=1: every component takes the mutant')
    DEALLOCATE(new_comb)
  END SUBROUTINE case_every_component_mutates

  ! <mutation_de> that names no strategy. The three IFs used to match none of
  ! them and the subroutine wrote NOTHING; the trial vector is now the parent,
  ! which selection rejects, rather than whatever was in memory, which it may
  ! accept. cr_de = 1 so that the crossover cannot be what keeps the parent.
  SUBROUTINE case_unknown_strategy()
    TYPE(populations) :: pop
    TYPE(opts) :: opts1
    TYPE(problem) :: problem1
    TYPE(algorithm_common_vars) :: common_vars
    TYPE(C_PTR) :: exp1
    REAL(KIND=DP), DIMENSION(:,:), ALLOCATABLE :: new_comb
    REAL(KIND=DP), DIMENSION(:), ALLOCATABLE :: bestx
    INTEGER :: i, bad

    exp1 = C_NULL_PTR
    CALL build(pop, opts1, problem1, common_vars, bestx, &
               REAL(-1.0d6, KIND=DP), REAL(1.0d6, KIND=DP), NV)
    opts1%globaloptions%cr_de = REAL(1.0d0, KIND=DP)
    opts1%globaloptions%mutation_de = ''
    CALL combine_differential_evolution(exp1, opts1, problem1, common_vars, &
                                        pop, new_comb, bestx)
    bad = 0
    DO i = 1, NR
       IF (differing(new_comb, pop, i) .NE. 0) bad = bad + 1
    END DO
    CALL check(bad .EQ. 0, &
        'an unnamed <mutation_de> leaves the parent, not uninitialised memory')
    DEALLOCATE(new_comb)
  END SUBROUTINE case_unknown_strategy

  ! The clamp. A narrow box and a mutation that leaves it by construction:
  ! bestx is -1000 and the box is [0, 100], so every mutant is far below XL.
  ! combine_scatter_search calls check_vector_in_hyper_bounds on its own
  ! combination matrix; this one never did.
  SUBROUTINE case_back_in_the_box()
    TYPE(populations) :: pop
    TYPE(opts) :: opts1
    TYPE(problem) :: problem1
    TYPE(algorithm_common_vars) :: common_vars
    TYPE(C_PTR) :: exp1
    REAL(KIND=DP), DIMENSION(:,:), ALLOCATABLE :: new_comb
    REAL(KIND=DP), DIMENSION(:), ALLOCATABLE :: bestx
    INTEGER :: i, j, outside

    exp1 = C_NULL_PTR
    CALL build(pop, opts1, problem1, common_vars, bestx, &
               REAL(0.0d0, KIND=DP), REAL(100.0d0, KIND=DP), NV)
    opts1%globaloptions%cr_de = REAL(1.0d0, KIND=DP)
    CALL combine_differential_evolution(exp1, opts1, problem1, common_vars, &
                                        pop, new_comb, bestx)
    outside = 0
    DO i = 1, NR
       DO j = 1, NV
          IF (new_comb(j,i) .LT. problem1%XL(j)) outside = outside + 1
          IF (new_comb(j,i) .GT. problem1%XU(j)) outside = outside + 1
       END DO
    END DO
    CALL check(outside .EQ. 0, &
        'a mutant outside the box is brought back to the bound')
    DEALLOCATE(new_comb)
  END SUBROUTINE case_back_in_the_box

  ! The row count is nvar and not common_vars%nrand. nrand is nvar only while
  ! <combination> is 1; with combination 2 it is 1, and the j loop writes rows
  ! 1..nvar -- nvar-1 rows past the end of every column. coshade.f90 already
  ! records the same rule at its own ALLOCATE. -fcheck=bounds turns the old
  ! sizing into an abort here, which is the point of running this case.
  SUBROUTINE case_rows_are_nvar()
    TYPE(populations) :: pop
    TYPE(opts) :: opts1
    TYPE(problem) :: problem1
    TYPE(algorithm_common_vars) :: common_vars
    TYPE(C_PTR) :: exp1
    REAL(KIND=DP), DIMENSION(:,:), ALLOCATABLE :: new_comb
    REAL(KIND=DP), DIMENSION(:), ALLOCATABLE :: bestx

    exp1 = C_NULL_PTR
    CALL build(pop, opts1, problem1, common_vars, bestx, &
               REAL(-1.0d6, KIND=DP), REAL(1.0d6, KIND=DP), 1)
    CALL combine_differential_evolution(exp1, opts1, problem1, common_vars, &
                                        pop, new_comb, bestx)
    CALL check(size(new_comb, 1) .EQ. NV, &
        'new_comb has nvar rows even when common_vars%nrand is 1')
    CALL check(size(new_comb, 2) .EQ. NR, &
        'and dim_refset columns')
    DEALLOCATE(new_comb)
  END SUBROUTINE case_rows_are_nvar

  ! A POPULATION THE DONOR DRAW CANNOT SERVE. The kernel draws five donors,
  ! distinct from the member and from each other, whatever the strategy reads,
  ! so it needs DE_MIN_POPULATION = 6 members. With 1 to 5 its rejection loops
  ! had no legal value and spun forever -- no clock read, no MPI call, no output
  ! -- which is how saCDE and hyper hung at dim 4 (hete_param_DE2 floored the
  ! population at 5) and in block 1om (the initial-population clamp after the
  ! time guard latched on a slave's 2nd or 3rd evaluation left 1 or 2 members).
  ! Before the fix this case never returns, and run_bounded's 120 s timeout
  ! fails block 1c.
  !
  ! The contract is draw_donors': no legal draw, so every trial vector is its
  ! parent for this generation, and not one random number is drawn. Every
  ! strategy, including the unnamed one, and every size from 0 (a slave whose
  ! guard latched on its first evaluation) to DE_MIN_POPULATION - 1. cr_de = 1,
  ! so that a mutation, had one happened, would show in every component.
  SUBROUTINE case_small_populations()
    CHARACTER(LEN=6), DIMENSION(4), PARAMETER :: STRATEGIES = &
        (/ 'best/1', 'best/2', 'rand/2', '      ' /)
    TYPE(populations) :: pop
    TYPE(opts) :: opts1
    TYPE(problem) :: problem1
    TYPE(algorithm_common_vars) :: common_vars
    TYPE(C_PTR) :: exp1
    REAL(KIND=DP), DIMENSION(:,:), ALLOCATABLE :: new_comb
    REAL(KIND=DP), DIMENSION(:), ALLOCATABLE :: bestx
    INTEGER :: n, s, i, j, bad_shape, bad_parent, bad_draws
    INTEGER(C_LONG_LONG) :: before

    exp1 = C_NULL_PTR
    bad_shape = 0
    bad_parent = 0
    bad_draws = 0
    DO n = 0, DE_MIN_POPULATION - 1
       DO s = 1, SIZE(STRATEGIES)
          CALL build(pop, opts1, problem1, common_vars, bestx, &
                     REAL(-1.0d6, KIND=DP), REAL(1.0d6, KIND=DP), NV)
          ! build makes NR members; keep the first n.
          DEALLOCATE(pop%refset%x)
          ALLOCATE(pop%refset%x(NV, n))
          DO i = 1, n
             DO j = 1, NV
                pop%refset%x(j,i) = REAL(10*i + j, KIND=DP)
             END DO
          END DO
          opts1%globaloptions%dim_refset = n
          opts1%globaloptions%cr_de = REAL(1.0d0, KIND=DP)
          opts1%globaloptions%mutation_de = STRATEGIES(s)
          before = donor_stub_calls()
          CALL combine_differential_evolution(exp1, opts1, problem1, common_vars, &
                                              pop, new_comb, bestx)
          IF (donor_stub_calls() .NE. before) bad_draws = bad_draws + 1
          IF ((size(new_comb, 1) .NE. NV) .OR. (size(new_comb, 2) .NE. n)) THEN
             bad_shape = bad_shape + 1
          ELSE
             DO i = 1, n
                IF (differing(new_comb, pop, i) .NE. 0) bad_parent = bad_parent + 1
             END DO
          END IF
          DEALLOCATE(new_comb)
       END DO
    END DO
    CALL check(bad_shape .EQ. 0, &
        'dim_refset 0..5: the kernel returns, new_comb is nvar x dim_refset')
    CALL check(bad_parent .EQ. 0, &
        'dim_refset 0..5: every trial vector is its parent, for every strategy')
    CALL check(bad_draws .EQ. 0, &
        'dim_refset 0..5: no random number is drawn')
  END SUBROUTINE case_small_populations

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

  INCLUDE 'combine_de.inc'

END PROGRAM test_de_crossover
