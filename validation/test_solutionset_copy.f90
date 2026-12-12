! The initial population is built in two passes. The first evaluates sizet
! candidates into outfunct1_VECTOR(1..sizet) and counts the includable ones in
! `counter`. The second copies the includable ones into solutionset -- and used
! to walk `do i = 1, counter` over a vector of length sizet.
!
! Those are different things. `counter` is how many entries are includable, not
! where they are: they sit wherever they sit in 1..sizet. Walking only the first
! `counter` positions therefore misses every includable candidate past that
! point, and the run throws away solutions it has already paid to evaluate. The
! two agree only when nothing failed, which is the case on the easy benchmarks.
!
! Reproduced here on a fixed pattern rather than on the cluster, because the
! seeds are time(NULL)*getpid() and a single before/after run would be noise
! rather than evidence.
!
!   gfortran -std=legacy -o t test_solutionset_copy.f90 && ./t
PROGRAM test_solutionset_copy
    IMPLICIT NONE
    INTEGER, PARAMETER :: SIZET = 10
    ! 6 of the 10 evaluations came back usable, and three of them sit past
    ! position 6 -- the situation a benchmark with infeasible regions produces
    INTEGER, PARAMETER :: include_flag(SIZET) = (/ 1, 0, 1, 0, 1, 0, 1, 0, 1, 1 /)
    INTEGER :: counter, copied_old, copied_new, i, failures

    failures = 0

    counter = 0
    DO i = 1, SIZET
        IF (include_flag(i) == 1) counter = counter + 1
    END DO
    WRITE (*,'(A,I0,A,I0,A)') 'candidates: ', SIZET, ', includable: ', counter, ''

    copied_old = copy(counter)     ! the bound the code used
    copied_new = copy(SIZET)       ! the bound it should have had

    WRITE (*,'(A,I0,A,I0)') 'copied with bound = counter: ', copied_old, ' of ', counter
    WRITE (*,'(A,I0,A,I0)') 'copied with bound = sizet  : ', copied_new, ' of ', counter

    CALL check(copied_new == counter, 'the whole vector keeps every includable candidate')
    CALL check(copied_old < counter, 'stopping at counter loses some of them')

    WRITE (*,*)
    IF (failures == 0) THEN
        WRITE (*,'(A)') 'PASSED (0 failures)'
    ELSE
        WRITE (*,'(A,I0,A)') 'FAILED (', failures, ' failures)'
        CALL EXIT(1)
    END IF

CONTAINS

    INTEGER FUNCTION copy(bound)
        INTEGER, INTENT(IN) :: bound
        INTEGER :: k, counter2
        counter2 = 1
        DO k = 1, bound
            IF (include_flag(k) == 1) counter2 = counter2 + 1
        END DO
        copy = counter2 - 1
    END FUNCTION copy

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

END PROGRAM test_solutionset_copy
