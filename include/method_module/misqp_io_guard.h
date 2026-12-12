#ifndef MISQP_IO_GUARD_H
#define MISQP_IO_GUARD_H
/* MISQP's own diagnostics must not end the run: see src/method_module/misqp_io_guard.c. */

/* Fortran (RUN_MISQP, misqp_interface.f90): install the guard (once per process,
   thread safe), and say once per process that some statements were dropped. */
void misqpioguard_(void);
void misqpioreport_(void);

/* Test hooks: GOT slots the guard rewrote (-1 before it ran, 0 when the library
   is not loaded or imports none of the eight), and statements dropped so far. */
int  misqp_io_guard_slots(void);
long misqp_io_dropped(void);
#endif
