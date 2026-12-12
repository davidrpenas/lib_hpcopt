! validation/test_misqp_io_own.f90 -- block 1mq. The program's own Fortran I/O,
! compiled by this compiler: it must still print once the MISQP guard has
! rewritten the library's I/O slots (test_misqp_io_guard.c).
SUBROUTINE own_fortran_write()
    IMPLICIT NONE
    WRITE (*,'(A)') 'own fortran io ok'
    CALL flush(6)
END SUBROUTINE own_fortran_write
