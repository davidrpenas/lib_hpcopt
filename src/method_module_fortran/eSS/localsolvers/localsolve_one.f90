! localsolve_one.f90 -- ONE local search through the production dispatch, for --localsolve-nist.
!
! run_localsolve_nist (src/localsolve_nist.c) drives fides, fides.gn, fidesc, fidesc.gn and the two nl2sol
! entries through their C wrappers, the way call_local_solver dispatches them. The other eight local
! solvers -- dhc and misqp
! (Fortran), the five NLopt ones and cmaes -- take what call_local_solver hands them: the problem, the options
! and the local-search state that ScatterSearch builds before its first local search. This is that set-up,
! the sequence of S2's and S3's one-search instruments of the 2026-10-21 programme (lsone, lsdrv, outside the
! library), so that the binary itself can run every local solver on NIST's official start points:
! problem_specifications, initlocaloptions, the constraint arrays, build_aux_local_search; the start point's
! cost, as the reference set knows it (ssm_evalfc); then call_local_solver.
!
! x comes in the method's coordinates -- natural, or with <log_search> 1 the sampling space's, the caller
! having mapped the official start point through N -- and the search's result goes back in them; f0 is the
! cost of the start, nev the evaluations the search made (the start's not counted). The box is the method's
! (problem_specifications reads it through chargebounds_). Returns 0, or 1 when the problem's dimension is
! not nvar_in.
MODULE localsolve_one
    USE iso_c_binding
    USE scattersearchtypes
    USE scattersearchfunctions
    USE common_functions
    USE localsolver
    USE funcevalinterface
    IMPLICIT NONE
CONTAINS
    ! exp1 and fitnessfunction are passed the way every C-called entry point of the eSS takes them: by
    ! reference, storage-associated with the experiment_total and the objective themselves, and only ever
    ! handed on (see sscattersearch).
    FUNCTION hpcopt_localsolve_one(exp1, fitnessfunction, nvar_in, x, f0, nev) RESULT(rc) &
            BIND(C, NAME="hpcopt_localsolve_one")
        TYPE(C_PTR), INTENT(INOUT) :: exp1
        TYPE(C_FUNPTR), INTENT(INOUT) :: fitnessfunction
        INTEGER(C_INT), INTENT(IN) :: nvar_in
        REAL(C_DOUBLE), DIMENSION(nvar_in), INTENT(INOUT) :: x
        REAL(C_DOUBLE), INTENT(OUT) :: f0
        INTEGER(C_LONG), INTENT(OUT) :: nev
        INTEGER(C_INT) :: rc
        TYPE(opts) :: opts1
        TYPE(problem) :: problem1
        TYPE(local_solver_help_vars) :: lsv
        TYPE(outfuction) :: outfunct
        INTEGER :: nvar, nconst, NPROC, status
        INTEGER(C_LONG) :: maxfunevals
        REAL(C_DOUBLE) :: ftarget
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE :: xa
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: fval
        INTEGER(C_INT) :: chargedimension, error

        rc = 1
        nev = 0
        f0 = 0d0
        status = 0
        nvar = 0
        error = chargedimension(exp1, nvar)
        if (nvar .NE. nvar_in) RETURN
        ! No evaluation budget and no target for the global phase there is none of: the local search's own
        ! budget is <evalmax> (chargelsevalmax), its time the run's <maxtime> (the guards).
        maxfunevals = INT(1e12, KIND = C_LONG)
        ftarget = -HUGE(1d0)
        CALL problem_specifications(exp1, problem1, opts1, nvar, ftarget, maxfunevals)
        CALL initlocaloptions(opts1)
        CALL init_inequality_constraints(problem1%neq, problem1%CL, problem1%CU)
        problem1%ineq = problem1%neq + problem1%ineq
        CALL calcnconst(problem1, nconst)
        CALL check_output_obj_funct(problem1, opts1, status, nconst)
        CALL build_aux_local_search(problem1, lsv, opts1, exp1)
        ALLOCATE(xa(nvar))
        xa = x
        outfunct = ssm_evalfc(exp1, fitnessfunction, xa, problem1, opts1, nconst, 0)
        f0 = outfunct%value
        CALL destroy_outfuction(outfunct)
        fval = f0
        NPROC = 1
        CALL call_local_solver(problem1, exp1, opts1, fitnessfunction, xa, fval, NPROC, nev, 0, lsv)
        x = xa
        DEALLOCATE(xa)
        rc = 0
    END FUNCTION hpcopt_localsolve_one
END MODULE localsolve_one
