! threshold_local is the radius of the distance filter that decides whether a
! refset candidate gets a local search at all: localsolver.f90 rejects every
! candidate whose distance to an already-refined point is NOT greater than it
! (the `dismin .GT. opts1%localoptions%threshold_local` loop). So the number is
! not cosmetic -- at 0 the filter rejects nothing and every candidate pays for a
! local search; at 1d0 on a normalised box it rejects almost everything.
!
! Nobody can set it from the outside: there is no <threshold_local> element in
! the XML and no field for it in the C local_options, so the value the run uses
! is whatever ssm_default installs and ssm_optset carries through. That makes it
! exactly the kind of constant that a merge edit can change by accident without
! a single caller complaining -- and its merge in ssm_optset was in fact
! commented out until 73d2c89. This pins the number and both paths to it.
!
! ssm_default, ssm_optset and create_new_opts live in scattersearchfunctions.f90,
! whose module chain cannot be linked into a unit test, so run_all_tests.sh
! extracts the three of them VERBATIM -- as block 1c already does with
! finalize_algorithm, ssm_local_filters and misqp_exit_status. A copy of them
! would stay green while the shipped ones rotted.
!
!   gfortran -ffree-line-length-none -std=legacy -cpp -o t \
!            scattersearchtypes.f90 test_threshold_local.f90 && ./t
MODULE threshold_host
    USE scattersearchtypes
    IMPLICIT NONE
CONTAINS
#include "ssm_threshold.inc"
END MODULE threshold_host

PROGRAM test_threshold_local
    USE scattersearchtypes
    USE threshold_host
    IMPLICIT NONE
    INTEGER, PARAMETER :: DP = SELECTED_REAL_KIND(P=PRECISION_D, R=RANGE_D)
    REAL(KIND=DP), PARAMETER :: EXPECTED = 1d-1
    TYPE(opts) :: default1, opts1, merged
    INTEGER :: failures

    failures = 0

    ! 1. The default itself.
    default1 = ssm_default()
    CALL check(default1%localoptions%threshold_local == EXPECTED, &
               'ssm_default sets threshold_local = 1d-1')

    ! 2. The path every run takes. The input module fills opts1 from the XML,
    !    which has no <threshold_local> element, so create_new_opts leaves it at
    !    the -1d0 "not given" mark and ssm_optset must not overwrite the default
    !    with it. This is the value the local search actually sees.
    CALL create_new_opts(opts1)
    opts1%empty                = 0
    opts1%localoptions%empty   = 0
    opts1%localoptions%solver  = 'dhc'
    opts1%localoptions%n1      = 1
    default1 = ssm_default()
    merged   = ssm_optset(default1, opts1)
    CALL check(merged%localoptions%threshold_local == EXPECTED, &
               'ssm_default + ssm_optset deliver threshold_local = 1d-1')

    ! 3. The same with no <local_options> block at all: the merge skips the
    !    whole local section, and the default has to survive that too.
    CALL create_new_opts(opts1)
    opts1%empty              = 0
    opts1%localoptions%empty = 1
    default1 = ssm_default()
    merged   = ssm_optset(default1, opts1)
    CALL check(merged%localoptions%threshold_local == EXPECTED, &
               'a run with no <local_options> block keeps threshold_local = 1d-1')

    ! 4. The other half of 73d2c89: a Fortran caller that DOES set the field
    !    must now have it carried through, like its fourteen siblings. Without
    !    the restored merge this reads 1d-1 and the caller is silently ignored.
    CALL create_new_opts(opts1)
    opts1%empty                          = 0
    opts1%localoptions%empty             = 0
    opts1%localoptions%solver            = 'dhc'
    opts1%localoptions%n1                = 1
    opts1%localoptions%threshold_local   = 0.25_DP
    default1 = ssm_default()
    merged   = ssm_optset(default1, opts1)
    CALL check(merged%localoptions%threshold_local == 0.25_DP, &
               'a caller-supplied threshold_local reaches the merged options')

    WRITE (*,*)
    IF (failures == 0) THEN
        WRITE (*,'(A)') 'PASSED (0 failures)'
    ELSE
        WRITE (*,'(A,I0,A)') 'FAILED (', failures, ' failures)'
        CALL EXIT(1)
    END IF

CONTAINS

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

END PROGRAM test_threshold_local
