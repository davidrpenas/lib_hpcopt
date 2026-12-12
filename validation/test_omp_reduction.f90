! A REDUCTION clause written on the line after an !$OMP directive, without the
! trailing & and without the !$OMP sentinel, is a Fortran comment. It compiles
! either way, so nothing about the build tells the two apart -- which is why
! three of them sat like that in scattersearchfunctions.f90 and
! misqp_interface.f90, leaving neval, counter and nfunc shared and incremented
! by every thread without atomicity.
!
! Both spellings are exercised below on the same loop. The fixed one is asserted
! to be exact; the old one is only reported, because a race is not obliged to
! lose an update on any particular run and a test that insists it does would
! fail at random. In practice, at this iteration count, it always does.
!
!   gfortran -fopenmp -O2 -o t test_omp_reduction.f90 && OMP_NUM_THREADS=4 ./t
PROGRAM test_omp_reduction
    IMPLICIT NONE
    INTEGER, PARAMETER :: N = 2000000
    INTEGER :: got_old, got_new, threads, failures
    INTEGER :: omp_get_max_threads

    failures = 0
    threads = 1
!$  threads = omp_get_max_threads()
    WRITE (*,'(A,I0)') 'threads: ', threads

    CALL count_old(N, got_old)
    CALL count_new(N, got_new)

    WRITE (*,'(A,I0,A,I0)') 'clause on a comment line : ', got_old, ' of ', N
    WRITE (*,'(A,I0,A,I0)') 'clause continued properly: ', got_new, ' of ', N

    IF (got_new == N) THEN
        WRITE (*,'(A)') 'ok  : the continued clause counts every iteration'
    ELSE
        WRITE (*,'(A)') 'FAIL: the continued clause lost updates'
        failures = failures + 1
    END IF

    IF (threads > 1) THEN
        IF (got_old < N) THEN
            WRITE (*,'(A)') 'ok  : the commented-out clause loses updates, as expected'
        ELSE
            WRITE (*,'(A)') 'note: the commented-out clause happened to survive this run'
        END IF
    ELSE
        WRITE (*,'(A)') 'note: one thread only, the race cannot show here'
    END IF

    WRITE (*,*)
    IF (failures == 0) THEN
        WRITE (*,'(A)') 'PASSED (0 failures)'
    ELSE
        WRITE (*,'(A,I0,A)') 'FAILED (', failures, ' failures)'
        CALL EXIT(1)
    END IF

CONTAINS

    ! exactly how the three sites were written
    SUBROUTINE count_old(n_, total)
        INTEGER, INTENT(IN) :: n_
        INTEGER, INTENT(OUT) :: total
        INTEGER :: i
        total = 0
 !$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) PRIVATE(i)
 !  REDUCTION(+:total) DEFAULT(SHARED)
        do i = 1, n_
            total = total + 1
        end do
 !$OMP END PARALLEL DO
    END SUBROUTINE count_old

    ! & at the end of the directive, sentinel at the start of the continuation
    SUBROUTINE count_new(n_, total)
        INTEGER, INTENT(IN) :: n_
        INTEGER, INTENT(OUT) :: total
        INTEGER :: i
        total = 0
 !$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) PRIVATE(i) &
 !$OMP REDUCTION(+:total) DEFAULT(SHARED)
        do i = 1, n_
            total = total + 1
        end do
 !$OMP END PARALLEL DO
    END SUBROUTINE count_new

END PROGRAM test_omp_reduction
