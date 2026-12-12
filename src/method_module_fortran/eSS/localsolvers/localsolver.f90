#define TIMELOCAL 1

MODULE localsolver
    USE iso_c_binding
    USE scattersearchtypes
    USE common_functions
    USE misqp_interface
    USE qsort_module
    USE funcevalinterface
    USE dhc_mod

    ! What call_dhc and call_misqp hand to lsbudgetreset. INTEGER and not
    ! INTEGER(C_LONG) on purpose: lsbudgetreset_ takes an int*, because the
    ! number it is given elsewhere is evals_per_iter, a plain INTEGER.
    INTEGER, PARAMETER :: LS_NO_EVAL_CAP = 0
    ! One WARNING per process for the misqp evaluation-cap floor below, not one
    ! per local search: on the MINLP template the eSS starts tens of thousands
    ! of them.
    INTEGER, SAVE :: misqp_cap_warned = 0
CONTAINS
! ----------------------------------------------------------------------
! SUBROUTINES build_aux_local_search
! ----------------------------------------------------------------------     
    SUBROUTINE build_aux_local_search(problem1,local_solver_vars, opts1, exp1)
        IMPLICIT NONE    
        TYPE(C_PTR), INTENT(INOUT) :: exp1
        TYPE(problem), INTENT(INOUT) :: problem1
        TYPE(opts), INTENT(INOUT) :: opts1
        TYPE(local_solver_help_vars), INTENT(INOUT) :: local_solver_vars   
        INTEGER :: evals, iter    
  
        CALL chargelsevalmax(exp1,local_solver_vars%evals_per_iter)

        ! Build auxiliary files in case local search is activated
        if (opts1%localoptions%empty .eq. 0) then
            if ( opts1%localoptions%solver(1:5) .EQ. 'misqp' ) then
               CALL ssm_aux_local_misqp (problem1,local_solver_vars)
            end if
        end if
       
        !Initialize variables local solver
        local_solver_vars%stage_1=1
        local_solver_vars%pass_misqp = 0
        local_solver_vars%stage_2=0
        local_solver_vars%n_minimum = 0;
        local_solver_vars%use_bestx = 0        
        ! Adaptive local-solver roulette (eLSHADEplus.m:513-514): both arms start
        ! with a third of the uniform draw and the remaining third skips the local
        ! search altogether. Only the arm that actually ran is re-weighted after
        ! that, by shade_update_roulette_weight.
        ! Seeded here, with the rest of the local-search cadence this routine owns,
        ! rather than at the one call site that spins the roulette today: every eSS
        ! variant builds its local-search state through this routine, so any future
        ! roulette gets usable weights instead of whatever the type was born with.
        ! A variant with no roulette simply never reads them.
        local_solver_vars%w1 = SHADE_ROULETTE_W_INIT
        local_solver_vars%w2 = SHADE_ROULETTE_W_INIT
        local_solver_vars%fbest_before = REAL(0.0, KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))
        if (opts1%localoptions%empty .eq. 0) then 
            local_solver_vars%n_critical = opts1%localoptions%n1
        end if
        
    END SUBROUTINE build_aux_local_search    

! ----------------------------------------------------------------------
! ls_skipped_mark / ls_skipped_since
! ----------------------------------------------------------------------
! THE EVALUATIONS A LOCAL SOLVER NEVER MADE.
!
! dhc and misqp count their own evaluations, and they count every call they
! made to the objective -- including the ones the run-time budget guard
! refused. A refused call runs no objective: it returns the non-evaluable
! sentinel immediately (ls_budget.c), which dhc reads as a neighbour that did
! not improve and misqp as a finite difference it cannot use. Added to
! numeval those calls inflate TOTAL EVALUATIONS with evaluations that never
! happened, which is the same pathology the eleven nfuneval sites in the eSS
! methods were fixed for -- there through outfunct%skipped, which a solver's
! own internal counter cannot see.
!
! So ask the guard instead. It counts every refusal of the run; the
! difference between a mark taken before the local call and the count after
! it is how many of that solver's evaluations were refusals. One mechanism,
! used by call_dhc and call_misqp alike. The counter is process-wide, so on
! an OpenMP build another thread's refusals can land inside the window; the
! subtraction is clamped to the solver's own count for that reason, and it
! can only ever undercount the evaluations, never invent them.
    FUNCTION ls_skipped_mark() RESULT(mark)
        IMPLICIT NONE
        INTEGER(C_LONG) :: mark
        INTEGER(C_LONG) :: lsbudgetskipped
        mark = lsbudgetskipped()
    END FUNCTION ls_skipped_mark

    FUNCTION ls_skipped_since(mark, counted) RESULT(n)
        IMPLICIT NONE
        INTEGER(C_LONG), INTENT(IN) :: mark, counted
        INTEGER(C_LONG) :: n
        INTEGER(C_LONG) :: lsbudgetskipped
        n = lsbudgetskipped() - mark
        if (n .LT. 0) n = 0
        if (n .GT. counted) n = counted
    END FUNCTION ls_skipped_since

    SUBROUTINE  call_dhc( problem1,exp1,opts1,fitnessfunction, x0, fval, numeval, local_solver_vars )
        IMPLICIT NONE
        ! fobj - fitnessfunction
        ! weight - opts%user%weight
        ! iterprint - opts%local%iterprint
        ! tolc - opts%user%tolc
        TYPE(local_solver_help_vars), INTENT(INOUT) :: local_solver_vars
        TYPE(problem), INTENT(INOUT) :: problem1
        TYPE(opts), INTENT(INOUT) :: opts1
        TYPE(C_PTR), INTENT(INOUT) :: exp1
        INTEGER(C_LONG), INTENT(INOUT) :: numeval
        INTEGER(C_LONG) :: eval
        ! The guard's refusal count before the search, so that the refusals
        ! dhc counted as evaluations can be taken back out. See
        ! ls_skipped_mark above.
        INTEGER(C_LONG) :: skipped_mark
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), INTENT(INOUT) ::fval
        TYPE(C_FUNPTR), INTENT(INOUT) :: fitnessfunction 
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE, INTENT(INOUT):: x0        
        INTEGER :: budget
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: initsize
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: thres
        ! THE START AS IT CAME. dhc searches the unit box and hands its point back
        ! denormalised, (X0 - XL)/(XU - XL) * (XU - XL) + XL, which is the start
        ! only up to rounding: a search that found nothing better returned a point
        ! a few ulps away from its start, and up to 2e-12 worse in relative cost
        ! (finding B of the NIST verification, 2026-10-23: mgh10, rat43, thurber,
        ! boxbod; 1 864 of 15 824 searches on mgh10). It returns the start itself.
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE :: xstart
        LOGICAL :: moved

        ALLOCATE(xstart(size(X0)))
        xstart = X0
        X0 = (X0 - problem1%XL)/(problem1%XU-problem1%XL)
        initsize = 1d-1
        budget = local_solver_vars%evals_per_iter

        ! The tol = 2 value FIRST, as the default, because the chain below
        ! covers only 1, 2 and 3: ANY other value left thres holding whatever
        ! was on the stack, and thres is dhc's convergence threshold. <tol>
        ! default (-1, input_module.c:740) is resolved to 2 by ssm_optset
        ! before it gets here, so the live hole is an input that names a tol
        ! outside 1..3 -- nothing validates <tol>. 1d-8 is the tol = 2 value,
        ! which is the default ssm_default names.
        thres = 1d-8
        if (opts1%localoptions%tol .EQ. 1) then
            thres = 1d-6
        else if (opts1%localoptions%tol .EQ. 3) then    
            thres = 1d-10
        end if
        
        ! Arm the smart-stopping guard for THIS local search, the same way the C
        ! wrappers arm it for nlopt/nl2sol/fides/cmaes (localsolvers.c). The
        ! reset is what makes the guard per-search: its call counter, its
        ! cost estimate and its check stride are static, so without it a second
        ! local search would inherit the first one's state.
        !
        ! LS_NO_EVAL_CAP and not evals_per_iter: dhc already enforces the
        ! evaluation budget itself, exactly, on every one of its evaluation
        ! sites (`numeval .GE. budget`). Handing the same number to the guard
        ! would only add a SECOND, looser cap that fires one stride early. What
        ! dhc never had is the run wall clock, and that is all the guard is
        ! asked to add here.
        CALL lsbudgetreset(LS_NO_EVAL_CAP)

        skipped_mark = ls_skipped_mark()
        CALL dhc(problem1,exp1,opts1,fitnessfunction,x0,initsize,thres,budget, eval, fval, moved)
        if (.NOT. moved) x0 = xstart
        DEALLOCATE(xstart)

        ! dhc's `eval` counts every call it made, refusals included.
        eval = eval - ls_skipped_since(skipped_mark, eval)
        numeval = numeval + eval
    END SUBROUTINE call_dhc
    
 
! ----------------------------------------------------------------------
! FUNCTION misqp_effective_eval_cap
! ----------------------------------------------------------------------
! The evaluation cap one misqp local search may spend: the user's <evalmax>,
! raised to a floor that depends on the dimension.
!
! misqp cannot take a single step without a finite-difference gradient, and
! that gradient is one evaluation per CONTINUOUS coordinate -- ncont of them,
! 116 for AMIGO B2 -- on top of the evaluation of the point itself. <evalmax>
! is a fixed number that knows nothing about the dimension, so on a large
! problem it falls below one gradient (B2 with <evalmax> 100 does not finish
! one), and a cap below one gradient does not shorten the search: it makes
! misqp hand its starting point back unchanged, every time.
!
! The floor is 3*(ncont+1): three complete gradients, so there is room for a
! couple of steps rather than exactly one. It is the same shape as the nl2sol
! precedent in localsolvers.c (evals_per_step * MIN_STEPS_FD, MIN_STEPS_FD = 3).
! Its own function so validation/test_misqp_eval_cap.f90 can pin it.
!
! AND 0 MEANS "NO CAP", not "a cap of zero". 0 is LS_NO_EVAL_CAP above, the
! number this module hands lsbudgetreset when a solver enforces its own
! evaluation budget and only the wall clock is wanted -- so the same integer
! carried two meanings here and the floor resolved the collision the wrong way:
! an <evalmax> of 0 came out as 3*(ncont+1), i.e. as a cap of 33 evaluations on
! a ten-coordinate problem for an input that asked for no cap at all, both in
! misqp's own budget test and in the guard. One meaning, chosen: not a positive
! cap is no cap, and the floor applies only to a cap that exists. A run that
! wants a small budget can ask for one; 0 is how it asks for none.
    FUNCTION misqp_effective_eval_cap(evals_per_iter, ncont) RESULT(cap)
        IMPLICIT NONE
        INTEGER, INTENT(IN) :: evals_per_iter, ncont
        INTEGER :: cap, floor_evals

        cap = evals_per_iter
        ! Normalised to exactly 0, the sentinel, so a negative never travels on
        ! as a cap that every counter is already past.
        if (cap .LE. 0) then
            cap = LS_NO_EVAL_CAP
            RETURN
        end if

        floor_evals = 3*(ncont + 1)
        if (floor_evals .GT. cap) then
            cap = floor_evals
        end if

    END FUNCTION misqp_effective_eval_cap

    SUBROUTINE  call_misqp( problem1,exp1,opts1,fitnessfunction, x0, fval, numeval, exitflag, local_solver_vars )
        IMPLICIT NONE
        ! fobj - fitnessfunction
        ! weight - opts%user%weight
        ! iterprint - opts%local%iterprint
        ! tolc - opts%user%tolc
        TYPE(local_solver_help_vars), INTENT(INOUT) :: local_solver_vars    
        TYPE(problem), INTENT(INOUT) :: problem1
        TYPE(opts), INTENT(INOUT) :: opts1
        TYPE(C_PTR), INTENT(INOUT) :: exp1
        INTEGER(C_LONG) :: nfunc
        ! See ls_skipped_mark: misqp counts a refused neighbour in nfunc.
        INTEGER(C_LONG) :: skipped_mark
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), INTENT(INOUT) ::fval
        TYPE(C_FUNPTR), INTENT(INOUT) :: fitnessfunction 
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE, INTENT(INOUT):: x0 
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE :: g
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: acc
        INTEGER(C_LONG), INTENT(INOUT) :: numeval
        INTEGER, INTENT(INOUT) :: exitflag
        INTEGER :: ifail
        INTEGER :: ncont, eval_cap
        INTEGER, DIMENSION(:), ALLOCATABLE :: RESULTG
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: valuecomp
        CHARACTER(len = 2) :: typesearch
        !ncont = size(X0)- problem1%int_var - problem1%bin_var
        !n = ncont + problem1%int_var + problem1%bin_var
        !m = size(problem1%XU) + size(problem1%XL) + problem1%neq

        ! The tol = 2 value first, for the same reason as in call_dhc above:
        ! a <tol> outside 1..3 left acc uninitialised, and acc is the accuracy
        ! requirement misqp works to.
        acc = opts1%useroptions%tolc
        if (opts1%localoptions%tol .EQ. 1) then
                     acc = opts1%useroptions%tolc*100
        else if (opts1%localoptions%tol .EQ. 3) then
                    acc = opts1%useroptions%tolc/100
        end if

        
        ! ONE cap for this local search, used by both things that can end it:
        ! the smart-stopping guard armed here and misqp's own budget test inside
        ! RUN_MISQP. It is the user's <evalmax> with the dimension-dependent
        ! floor under it, which is what lets the guard be armed with a number at
        ! all.
        !
        ! This used to be LS_NO_EVAL_CAP, i.e. the guard was given no evaluation
        ! cap and only watched the wall clock, because arming it with a bare
        ! evals_per_iter stopped the local search part way through misqp's FIRST
        ! finite-difference gradient on any problem with ncont > evalmax (AMIGO
        ! B2: ncont 116, <evalmax> 100) -- every time, so misqp handed its
        ! starting point back unchanged and never optimised anything. Measured
        ! on B2/saCeSS, maxtime 90: final fx 672.07 with the bare cap against
        ! 397.00 with none. misqp_effective_eval_cap removes that failure mode
        ! at the source: the cap can no longer be smaller than one gradient.
        ncont = misqp_continuous_count(size(x0), problem1%int_var, problem1%bin_var)
        eval_cap = misqp_effective_eval_cap(local_solver_vars%evals_per_iter, ncont)
        if (eval_cap .GT. local_solver_vars%evals_per_iter) then
            if (misqp_cap_warned .EQ. 0) then
                misqp_cap_warned = 1
                WRITE (*,'(A,I0,A,I0,A,I0,A)') &
                    "WARNING: <evalmax>=", local_solver_vars%evals_per_iter, &
                    " is not enough for misqp with ncont=", ncont, &
                    ": one finite-difference gradient costs ncont+1 evaluations. Raising the "// &
                    "local evaluation cap to ", eval_cap, &
                    " evaluations. Adjust <evalmax> in the XML for a different budget."
            end if
        end if

        CALL lsbudgetreset(eval_cap)

        skipped_mark = ls_skipped_mark()
        CALL RUN_MISQP( problem1,exp1,opts1,fitnessfunction,acc, x0, fval, nfunc, ifail, g, local_solver_vars, &
                        eval_cap  )
        
        
        if (ALLOCATED(g)) then
            typesearch = "GE"
            valuecomp = -1d0 * opts1%useroptions%tolc
            CALL find_in_vector(g, valuecomp, RESULTG, typesearch)

            if ((misqp_exit_status(fval) .EQ. 1) .AND. (ALLOCATED(RESULTG))) then
                exitflag=1
            else
                exitflag=-1
            end if
        else
            exitflag = misqp_exit_status(fval)
        end if

        ! nfunc counts every call misqp made, refusals included.
        nfunc = nfunc - ls_skipped_since(skipped_mark, nfunc)
        numeval = numeval + nfunc

    END SUBROUTINE call_misqp

! ----------------------------------------------------------------------
! FUNCTION misqp_exit_status
! ----------------------------------------------------------------------
! Whether a cost misqp returned should count as converged. `fval .NE. NAN` is
! always TRUE under IEEE (any comparison against a NaN, including this one,
! evaluates to false) so it never caught a NaN cost; `fval .NE. INF` only ever
! caught +infinity (INF here is DBL_MAX, from setdblmax) and had no guard
! against -infinity at all. Both bugs let call_misqp report exitflag = 1
! (success) for a NaN, +infinite or -infinite fval.
!
! Correct tests, nested rather than combined with .AND. (the codebase rule:
! Fortran .AND. does not short-circuit): `fval .EQ. fval` is false only for
! NaN; `ABS(fval) .LT. HUGE(fval)` is false for either infinity.
    FUNCTION misqp_exit_status(fval) RESULT(status)
        IMPLICIT NONE
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), INTENT(IN) :: fval
        INTEGER :: status
        status = -1
        if (fval .EQ. fval) then
            if (ABS(fval) .LT. HUGE(fval)) then
                status = 1
            end if
        end if
    END FUNCTION misqp_exit_status

SUBROUTINE call_local_solver(problem1, exp1, opts1, fitnessfunction, x0, fval, NPROC, neval, centercriteria, &
                                    local_solver_vars)
       IMPLICIT NONE
       TYPE(local_solver_help_vars), INTENT(INOUT) :: local_solver_vars
       TYPE(problem), INTENT(INOUT) :: problem1
       TYPE(opts), INTENT(INOUT) :: opts1
       TYPE(C_PTR), INTENT(INOUT) :: exp1
       INTEGER, INTENT(INOUT) ::  NPROC
       INTEGER, INTENT(IN) :: centercriteria
       INTEGER(C_LONG), INTENT(INOUT) :: neval
       REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), INTENT(INOUT) :: fval
       TYPE(C_FUNPTR), INTENT(INOUT) :: fitnessfunction
       REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: x0
       INTEGER :: exitflag, opt
       INTEGER(C_LONG) :: iter
       INTEGER :: idp, getidp, num_algo
       ! iter was UNINITIALISED: NL2SOL_pe overwrites it and callnlopt_ never
       ! reads it, but callcmaes_ does (stopMaxIter). 0 = use the solver's own
       ! default.
       iter = 0
       idp = getidp(exp1)

       ! HPCOPT_CHECK_BOX=1: the start point handed to the local solver must lie
       ! in [lb, ub] (evaluationinterface.c). One integer test when it is off.
       CALL hpcopt_check_box_ls(exp1, x0, size(x0), opts1%localoptions%solver)

       ! NL2SOL (least-squares, gradient-based)
       ! The last argument is NL2SOL_pe's 'gradient' flag:
       ! 1 => dn2gb_ (ANALYTICAL Jacobian), 0 => dn2fb_ (finite differences).
       ! It was INVERTED: dn2gb ran dn2fb and vice versa, so the analytical
       ! Jacobian was never used and every 'dn2gb' spent p+1 residual
       ! evaluations per Jacobian (with p=116 and evalmax=100 it did not even
       ! complete one: niter=0).
       if ( opts1%localoptions%solver(1:12) .EQ. 'nl2sol.dn2gb' ) then
            CALL callnl2sol(exp1, fitnessfunction, x0, neval, &
                 local_solver_vars%evals_per_iter, iter, NPROC, 1)

       else if ( opts1%localoptions%solver(1:12) .EQ. 'nl2sol.dn2fb' ) then
            CALL callnl2sol(exp1, fitnessfunction, x0, neval, &
                 local_solver_vars%evals_per_iter, iter, NPROC, 0)

       ! MISQP
       else if ( opts1%localoptions%solver(1:5) .EQ. 'misqp' ) then
            CALL call_misqp(problem1, exp1, opts1, fitnessfunction, &
                 x0, fval, neval, exitflag, local_solver_vars)

       ! DHC (derivative-free)
       else if ( opts1%localoptions%solver(1:3) .EQ. 'dhc' ) then
            CALL call_dhc(problem1, exp1, opts1, fitnessfunction, &
                 x0, fval, neval, local_solver_vars)

       ! NLopt derivative-free: SBPLX (id=0)
       else if ( opts1%localoptions%solver(1:11) .EQ. 'nlopt.SBPLX' ) then
            num_algo = 0
            CALL callnlopt(exp1, fitnessfunction, x0, fval, neval, &
                 local_solver_vars%evals_per_iter, iter, &
                 problem1%XU, problem1%XL, num_algo)

       ! NLopt derivative-free: Nelder-Mead (id=1)
       else if ( opts1%localoptions%solver(1:12) .EQ. 'nlopt.BOBYQA' ) then
            num_algo = 1
            CALL callnlopt(exp1, fitnessfunction, x0, fval, neval, &
                 local_solver_vars%evals_per_iter, iter, &
                 problem1%XU, problem1%XL, num_algo)

       ! NLopt derivative-free: PRAXIS (id=2)
       else if ( opts1%localoptions%solver(1:12) .EQ. 'nlopt.PRAXIS' ) then
            num_algo = 2
            CALL callnlopt(exp1, fitnessfunction, x0, fval, neval, &
                 local_solver_vars%evals_per_iter, iter, &
                 problem1%XU, problem1%XL, num_algo)

       ! NLopt gradient-based: L-BFGS (id=3)
       else if ( opts1%localoptions%solver(1:11) .EQ. 'nlopt.LBFGS' ) then
            num_algo = 3
            CALL callnlopt(exp1, fitnessfunction, x0, fval, neval, &
                 local_solver_vars%evals_per_iter, iter, &
                 problem1%XU, problem1%XL, num_algo)

       ! NLopt gradient-based: VAR1 (id=4)
       else if ( opts1%localoptions%solver(1:10) .EQ. 'nlopt.VAR1' ) then
            num_algo = 4
            CALL callnlopt(exp1, fitnessfunction, x0, fval, neval, &
                 local_solver_vars%evals_per_iter, iter, &
                 problem1%XU, problem1%XL, num_algo)

       ! CMAES
       ! FIDES: interior reflective trust region (Coleman-Li), two engines:
       ! fidesc (the C translation of fides 0.8.2, vendored in src/fidesc,
       ! callfidesc_) and fides-cpp (parPE's tree, callfides_). All four names
       ! begin with 'fides' and a short test also matches every longer name that
       ! starts with it, so the order is fidesc.gn, fidesc, fides.gn, fides:
       ! 'fidesc.gn'(1:6) is 'fidesc', and 'fidesc'(1:5) and 'fides.gn'(1:5)
       ! are 'fides'. callfidesc takes exactly callfides' arguments (mode 1 =
       ! Gauss-Newton Hessian, 0 = BFGS).
       else if ( opts1%localoptions%solver(1:9) .EQ. 'fidesc.gn' ) then
            CALL callfidesc(exp1, fitnessfunction, x0, fval, neval, &
                 local_solver_vars%evals_per_iter, iter, problem1%XU, problem1%XL, 1)

       else if ( opts1%localoptions%solver(1:6) .EQ. 'fidesc' ) then
            CALL callfidesc(exp1, fitnessfunction, x0, fval, neval, &
                 local_solver_vars%evals_per_iter, iter, problem1%XU, problem1%XL, 0)

       else if ( opts1%localoptions%solver(1:8) .EQ. 'fides.gn' ) then
            CALL callfides(exp1, fitnessfunction, x0, fval, neval, &
                 local_solver_vars%evals_per_iter, iter, problem1%XU, problem1%XL, 1)

       else if ( opts1%localoptions%solver(1:5) .EQ. 'fides' ) then
            CALL callfides(exp1, fitnessfunction, x0, fval, neval, &
                 local_solver_vars%evals_per_iter, iter, problem1%XU, problem1%XL, 0)

       else if ( opts1%localoptions%solver(1:5) .EQ. 'cmaes' ) then
			CALL callcmaes(exp1, fitnessfunction, x0, fval, neval, &
				local_solver_vars%evals_per_iter, iter, problem1%XU, problem1%XL)
 
 !      ! IPOPT (gradient-based, L-BFGS Hessian)
 !      else if ( opts1%localoptions%solver(1:5) .EQ. 'ipopt' ) then
 !           iter = 100
 !           CALL callipopt(exp1, fitnessfunction, x0, fval, neval, &
 !                local_solver_vars%evals_per_iter, iter, &
 !                problem1%XU, problem1%XL)

       else
            ! FINAL ELSE: without it, a name that passes the whitelist but
            ! matches no branch fell through here and the subroutine returned
            ! DOING NOTHING, with neither an error nor a warning. That was the
            ! state of 'nlopt.BOBYQA' (it compared 15 characters and the name is
            ! 12 long, fixed in 4122a53) and it is still the state of 'ipopt',
            ! whose branch is commented out. The symptom is hard to read: eSS
            ! fires hundreds of local searches that consume nothing and never
            ! improve anything.
            WRITE(*,*) "ERROR: local solver not dispatched: [", &
                       TRIM(opts1%localoptions%solver), "]. It is on the input ", &
                       "whitelist but has no branch in localsolver.f90."
            CALL flush(6)
            STOP 13

       end if
   END SUBROUTINE call_local_solver

! ----------------------------------------------------------------------
! SUBROUTINE transform_norm
! ----------------------------------------------------------------------
   SUBROUTINE transform_norm ( oldmt, newmt, UB, LB)
       IMPLICIT NONE
       REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:,:), ALLOCATABLE, INTENT(IN) :: oldmt
       REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:,:), ALLOCATABLE, INTENT(INOUT) ::  newmt
       REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE, INTENT(IN) :: UB, LB
       REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE :: new, old
       INTEGER :: z, j, DIMEN(2) 
       
       DIMEN = shape(oldmt)
       ALLOCATE(new(DIMEN(1)))
       ALLOCATE(old(DIMEN(1)))
       
          ! EVERY coordinate is x / (ub - lb), the one on its lower bound included:
          ! the distances the stage-2 filter ranks start points by are then the
          ! differences over the range. A first branch sent x == lb to 0, which
          ! agrees with x / (ub - lb) only when lb = 0 and otherwise moved a point
          ! on its bound by lb / (ub - lb) -- every log-variant box, and most
          ! natural ones (review of feat/log-search, 2026-10-21; the degenerate
          ! boxes below are unchanged). Block 1na: test_transform_norm.f90.
          do j=1,DIMEN(2)
            old = oldmt(:,j)
            do z=1,DIMEN(1)
                if  ( (abs(LB(z)) + abs(UB(z))) .eq. 0 ) then
                    new(z) = 0d0
                else if  ( LB(z) .eq. UB(z) ) then
                    new(z) = 0d0
                else
                      new(z) = old(z) / ( UB(z) - LB(z) )
                end if
            end do
            newmt(:,j) = new
          end do
       DEALLOCATE(new)
       DEALLOCATE(old)
       
   END SUBROUTINE transform_norm



! ----------------------------------------------------------------------
! SUBROUTINE matrix_eucl_dist
! ----------------------------------------------------------------------
   SUBROUTINE matrix_eucl_dist ( a, b , res)
       IMPLICIT NONE
       REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:,:), ALLOCATABLE, INTENT(IN) :: a, b
       REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:,:), ALLOCATABLE, INTENT(INOUT) :: res
       REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: sum
       INTEGER :: i, j, z, DIMEN(2), DIMEN2(2)
       
       DIMEN = shape(res)
       DIMEN2 = shape(a)
       do i=1,  DIMEN(1)
           do j=1, DIMEN(2)
               sum = 0d0
               do z=1,DIMEN2(1)
                    sum =  sum + (a(z,j) - b(z,i))**2d0
               end do
               res(i,j) =  REAL(sqrt(dabs(sum)), KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))             
           end do
       end do
   END SUBROUTINE matrix_eucl_dist   
   
! ----------------------------------------------------------------------
! SUBROUTINE ssm_isdif2
! ----------------------------------------------------------------------
   SUBROUTINE ssm_isdif2(x,group,tol,flag,f,ind,ind2)
       IMPLICIT NONE
       REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE, INTENT(IN) :: x
       REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:,:), ALLOCATABLE, INTENT(INOUT) :: group
       REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), INTENT(IN) :: tol 
       INTEGER, INTENT(IN) :: flag
       INTEGER :: i, DIMEN(2)
       REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), INTENT(INOUT) :: f
       REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: eps
       INTEGER, DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: ind, ind2
       INTEGER, DIMENSION(:), ALLOCATABLE :: ind_aux, aaa, indexfind
       REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), ALLOCATABLE, DIMENSION(:) :: num, denom, difference
       CHARACTER(len = 2) :: typesearch
       
       typesearch = "LT"
       eps = 2.2204d-016
       DIMEN = shape(group)
       f=0d0
       
       do i=1,DIMEN(2)
           ! EVERY STORED SOLUTION GETS THE SAME RELATIVE TEST (MATLAB's
           ! ssm_isdif2: denom(denom < eps) = 1, then dif >= tol, per solution).
           ! typesearch is "GE" for the tolerance test below, and was set back
           ! to "LT" only once, before this loop: from the second column on the
           ! eps test read "denom >= eps", every ordinary denominator became 1
           ! and the relative 1 % test an absolute one (negative-variable
           ! review, 2026-10-23; test_ssm_isdif2.f90, block 1zv).
           typesearch = "LT"
           ALLOCATE(num(size(x)))
           ALLOCATE(denom(size(x)))
           ALLOCATE(difference(size(x)))
           num = abs(x-group(:,i) )
           denom = min(abs(x),abs(group(:,i)))
           CALL find_in_vector(denom, eps, indexfind, typesearch)
           if (ALLOCATED(indexfind)) then
               denom(indexfind) = 1
               DEALLOCATE(indexfind)
           end if
           difference = num / denom
           typesearch = "GE"
           CALL find_in_vector(difference, tol, aaa, typesearch)


           if (flag .eq. 1 ) then
               if (.not. ALLOCATED(aaa)) then
                   f = f + 1d0
                   if ( .not. ALLOCATED( ind ) ) then
                       ALLOCATE(ind (1) )
                       ind(1) = i
                   else
                       ALLOCATE( ind_aux ( size(ind) + 1 ) )
                       ind_aux(size(ind) + 1) = i
                       CALL MOVE_ALLOC(ind_aux,ind)
                   end if
               end if
           else if ( flag .eq. 2) then
               if  ( ALLOCATED(aaa) .and. (size(aaa) .ne. size(x) ) ) then 
                       if ( .not. ALLOCATED( ind ) ) then
                            ALLOCATE(ind (1) )
                            ind(1) = i
                       else
                            ALLOCATE( ind_aux ( size(ind) + 1 ) )
                            ind_aux(size(ind) + 1) = i
                            CALL MOVE_ALLOC(ind_aux,ind)
                       end if
               else
                       if ( .not. ALLOCATED( ind2 ) ) then
                            ALLOCATE(ind2 (1) )
                            ind2(1) = i
                       else
                            ALLOCATE( ind_aux ( size(ind2) + 1 ) )
                            ind_aux(size(ind2) + 1) = i
                            CALL MOVE_ALLOC(ind_aux,ind2)
                       end if
               end if
           end if
           
           if (ALLOCATED( denom) )DEALLOCATE(denom)
           if (ALLOCATED( difference) )DEALLOCATE(difference)
           if (ALLOCATED( num) )DEALLOCATE(num)
           if (ALLOCATED( aaa) ) DEALLOCATE(aaa)
           
       end do
       
   END SUBROUTINE ssm_isdif2   

! ----------------------------------------------------------------------
! SUBROUTINE ssm_local_filters
! ----------------------------------------------------------------------       
   SUBROUTINE ssm_local_filters(exp1, problem1, fitnessfunction, opts1,local_solver_var, common_vars, results, time, &
                    childset,xbest,fbest,numeval,fbest_lastiter,refset,refset_change,centercriteria,from_refset) 
        IMPLICIT NONE
        TYPE(algorithm_common_vars) :: common_vars
        TYPE(time_ess) :: time        
        TYPE(local_solver_help_vars), INTENT(INOUT) :: local_solver_var
        TYPE(C_PTR), INTENT(INOUT) :: exp1 
        TYPE(resultsf), INTENT(INOUT) :: results
        TYPE(C_FUNPTR), INTENT(INOUT) :: fitnessfunction 
        TYPE(opts), INTENT(INOUT) :: opts1
        ! TARGET so that startset below can point at one of them. They are
        ! two different actual arguments at every call site, so pointing at
        ! one aliases nothing: the caller never has to pass the same set twice.
        TYPE(Refsettype), INTENT(INOUT), TARGET :: childset, refset
        ! .TRUE. when the caller wants the local search to start from the
        ! population instead of from the children of the generation that has
        ! just been through selection. eLSHADE+ (elshade_local_filters.m:4-45,
        ! 129-147) ranks the Refset and writes the local solution back into
        ! Refset(I,:); the eSS variants rank their childset and go back
        ! through parent_index. Absent means .FALSE., so they are untouched.
        LOGICAL, INTENT(IN), OPTIONAL :: from_refset
        ! THE BUDGET LEFT FOR THIS SEARCH (ls_budget_search_cap): the cap as
        ! configured, the cap for this one call, and the facts it is decided on.
        ! A search skipped for want of budget is noted in ls_budget.c
        ! (budgetcountnotesearch), where COSHADE's roulette reads it
        ! (budgetcountlsskipped): the dummy arguments above are master's, so
        ! the callers of every other method need no recompilation.
        INTEGER :: cap_saved, cap_now
        LOGICAL :: budget_skip
        INTEGER(C_INT) :: budget_skip_flag
        INTEGER(C_LONG) :: view, min_evals
        ! ls_budget.c: whether the count exchange of saCeSS and COSHADE is armed
        ! for this solve, the run's total as this rank knows it (after receiving
        ! the other ranks' counts and sending its own when due), and the number
        ! of ranks that evaluate in the loop.
        INTEGER(C_INT) :: budgetcountarmed
        INTEGER(C_LONG) :: budgetcountsyncview
        INTEGER(C_INT) :: budgetcountevaluating
        ! localsolvers.c: the fewest evaluations an nl2sol search runs with.
        INTEGER(C_LONG) :: lsnl2solminevals
        ! 8-byte, as in scattersearch.f90 and shade.f90: a default-integer
        ! SYSTEM_CLOCK wraps every 24.86 days of uptime (only read under TIMELOCAL).
        INTEGER(KIND=8) :: clock_rate, clock_start, clock_stop
        INTEGER, INTENT(IN) ::  centercriteria
        INTEGER(C_LONG), INTENT(INOUT) :: numeval
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)),  DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: fbest_lastiter
        TYPE(problem), INTENT(INOUT) :: problem1
        INTEGER, DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: refset_change 
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)),DIMENSION(:,:),ALLOCATABLE :: new_initial_points, &
                                                                                        new_local_solutions
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)),DIMENSION(:),ALLOCATABLE :: new_local_solutions_values, &
                                                                                                   new_initial_points_values
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: xbest,fbest
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE :: temp_fpen
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE :: minimum, X0, X, dismin, child_points, &
                                                                             dismin_save
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:,:), ALLOCATABLE :: local_init, child_norm, &
                                                                                local_init_norm, repmat, dist
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: F0, indexj, fval, f11
        INTEGER, DIMENSION(:), ALLOCATABLE :: I, indrefset, indmin, ind11, ind12
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) ::  calctimeMPI, cputime1
        INTEGER :: ind,j,nconst, DIMEN(2), DIMEN2(2), add_local
        INTEGER :: iparent
        ! The set the start point is ranked over: the population when the
        ! caller asked for it, the children otherwise. One body serves both.
        TYPE(Refsettype), POINTER :: startset
        LOGICAL :: use_refset
        ! "There is something in the start set to choose a start point from",
        ! settled ONCE, above the stage_1/stage_2 split, because both stages
        ! index it and only one of them used to check. See the block below.
        LOGICAL :: startset_usable
        ! "The point this call would start from is not a real cost." Set after
        ! the selection and read instead of running a local search from it.
        LOGICAL :: skip_local
        ! "minloc gave an index both startset%x and startset%fpen can be read
        ! at." See the balance >= 0 branch.
        LOGICAL :: picked
        TYPE(outfuction) :: outfunct
        INTEGER :: MODE,  sizelocal
        INTEGER :: idp, par, getidp
        INTEGER(C_LONG) :: last_evals
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: MAX_DBL

        CALL setdblmax(MAX_DBL)
        par = 0
        idp = 0
       
        idp = getidp(exp1)
       
        ! Nested IF: .and. does not short-circuit, and PRESENT has to be
        ! settled before from_refset is read.
        use_refset = .FALSE.
        if (PRESENT(from_refset)) then
            use_refset = from_refset
        end if
        if (use_refset) then
            startset => refset
        else
            startset => childset
        end if

        ALLOCATE(X0(common_vars%nvar))
        ALLOCATE(X(common_vars%nvar))
        ! I(1) is the child whose refset parent a local solution would replace.
        ! It was allocated inside three of the branches below and read outside
        ! all of them, so the paths that set nothing left it undefined -- or
        ! unallocated. 0 means "no parent to replace" and is checked at the one
        ! place it is used.
        ALLOCATE(I(1))
        I(1) = 0
        ! The `if (F0 .EQ. MAX_DBL)` fallback further down tests for a
        ! sentinel nothing ever wrote. On the balance<0 path, where X0/F0
        ! are only assigned for a child above threshold_local, no such
        ! child left both of them holding whatever was on the stack -- and
        ! the guard, reading that same uninitialised F0, did not fire.
        F0 = MAX_DBL
        X0 = xbest

        ! IS THERE ANYTHING TO CHOOSE A START POINT FROM? Settled here, ABOVE
        ! the stage_1/stage_2 split, because BOTH stages index the start set and
        ! only stage_2 used to ask. baadc8c put the guard inside the stage_2
        ! branch; the stage_1 branch below still did minval/minloc(startset%fpen)
        ! and startset%x(:,ind) on whatever was there, and it is reachable on an
        ! empty set: the branch is taken on the FIRST local search of a run, and
        ! the cooperative methods destroy and re-create the refset around a
        ! migration (asynchronous_slave_acess, asynchronous_acess_dist), so a
        ! first local search can meet an empty one. `minimum(1) .LT. fbest(1)`
        ! does not save it either -- fbest(1) is INFINITE before the first
        ! improvement and minval of an EMPTY array is +HUGE, which IS less than
        ! Inf, so the branch that reads startset%x(:,0) is the one taken.
        !
        ! Separate nested IFs and not one .AND./.OR.: Fortran does not promise
        ! to short-circuit either, and size() of an unallocated array is not
        ! defined. fpen is tested as well as x because the balance branches
        ! index BOTH and nothing here guarantees they have the same extent.
        startset_usable = .FALSE.
        if (ASSOCIATED(startset)) then
            if (ALLOCATED(startset%x)) then
                if (ALLOCATED(startset%fpen)) then
                    if (size(startset%x, 2) .GE. 1) then
                        if (size(startset%fpen) .GE. 1) startset_usable = .TRUE.
                    end if
                end if
            end if
        end if

        if (opts1%localoptions%empty .eq. 0) then
          if (local_solver_var%stage_1 .eq. 1) then
            if (.NOT. startset_usable) then
                ! Nothing to rank. The incumbent is what every other branch
                ! falls back to and it is what this one falls back to.
                X0 = xbest
                F0 = fbest(1)
            else
            ALLOCATE(minimum(1) )
            minimum = minval(startset%fpen)
            I = minloc(startset%fpen)
            ind = I(1)
            if (minimum(1) .LT. fbest(1) ) then
                X0 =  startset%x(:,ind)
                F0 =  minimum(1)
            else
                X0 = xbest
                F0 = fbest(1)
            end if
            DEALLOCATE(minimum)
            end if
            ! OUTSIDE the guard: these two belong to "stage 1 has happened",
            ! not to "stage 1 found a start point". n_critical is what
            ! ssm_local_filters is asked about on the next call and use_bestx
            ! is consumed once; skipping them on an empty set would change the
            ! schedule of every later local search, which is not what an empty
            ! set means.
            local_solver_var%n_critical = opts1%localoptions%n2
            
            if (opts1%localoptions%bestx .eq. 1) then
                local_solver_var%use_bestx=0
            end if
            
            
          else if (local_solver_var%stage_2 .eq. 1 ) then 
            ! An EMPTY start set has nothing to choose from. shape(startset%x)(2)
            ! is then 0, so child_norm, dist, dismin and child_points all come out
            ! zero-length, and minloc of a zero-length array is 0 by the standard
            ! -- which made "X0 = startset%x(:,I(1))" below read column 0, one
            ! column before the array. Measured rather than inferred: with
            ! -fcheck=bounds the two-node cooperative run says
            !     Index '0' of dimension 2 of array 'startset' outside of
            !     expected range (1:0)          localsolver.f90:782
            ! and AddressSanitizer reports the same read as a heap-buffer-overflow
            ! on every rank of saCeSS and aCeSS_dist (task 6.7). It is the defect
            ! family task 6.6 fixed in initbestvars: minloc of an empty array is 0.
            ! WHY the cooperative refset can be empty at all belongs to the
            ! cooperative protocol and is recorded for task 6.9; this guard only
            ! stops the read.
            ! The three tests that used to be spelled out here -- ASSOCIATED,
            ! ALLOCATED and size >= 1 -- are now startset_usable, settled once
            ! above the stage_1/stage_2 split so that stage_1 is covered by the
            ! same decision. Falling back to the incumbent is what the two
            ! branches below already do whenever there is nothing usable to
            ! start from.
            if (.NOT. startset_usable) then
                X0 = xbest
                F0 = fbest(1)
            ! local_solutions and initial_points are only ever allocated on
            ! the path that records an evaluable local solution, so a first
            ! local search that came back non-evaluable leaves them
            ! unallocated and the shape() below is undefined. Falling back to
            ! the incumbent is what the bestx branch already does.
            else if ((.not. ALLOCATED(local_solver_var%local_solutions)) .OR. &
                (.not. ALLOCATED(local_solver_var%initial_points))) then
                X0 = xbest
                F0 = fbest(1)
            else if ((opts1%localoptions%bestx .eq. 1).AND.(local_solver_var%use_bestx .eq. 1)) then
                X0 = xbest
                F0 = fbest(1)
                local_solver_var%use_bestx = 0
            else
                    DIMEN  =  shape(local_solver_var%local_solutions)
                    DIMEN2 =  shape(local_solver_var%initial_points)
                    ALLOCATE( local_init(common_vars%nvar,DIMEN2(2) + DIMEN(2) ))
                    local_init(:, 1:DIMEN(2) ) = local_solver_var%local_solutions
                    local_init(:, (DIMEN(2)+1): (DIMEN2(2) + DIMEN(2)) ) = local_solver_var%initial_points
                    
                    DIMEN =  shape(local_init)
                    ALLOCATE( local_init_norm(common_vars%nvar, DIMEN(2)) )
                    DIMEN =  shape(startset%x)
                    ALLOCATE( child_norm(common_vars%nvar, DIMEN(2)) )
                    
                    CALL transform_norm(local_init, local_init_norm, problem1%XU, problem1%XL)
                    CALL transform_norm(startset%x, child_norm, problem1%XU, problem1%XL)
                    
                    DIMEN = shape(local_init_norm)
                    DIMEN2 = shape(child_norm)
                    
                    ALLOCATE(dist(DIMEN(2), DIMEN2(2)))
                    CALL matrix_eucl_dist(child_norm,local_init_norm, dist )
                           
                    DIMEN = shape(dist)
                    ALLOCATE(dismin( DIMEN(2) ))
                    ALLOCATE(dismin_save( DIMEN(2)) )
 
                    IF ( opts1%localoptions%balance .GE. 0 ) THEN
                        dismin = minval(dist,DIM=1)
                        dismin_save = dismin
                        dismin = (-1.0d0) * dismin
                        ALLOCATE(indmin(  size(dismin) ))
                        call QsortC_ind(dismin, indmin)
                    
                        ALLOCATE(temp_fpen( size(startset%fpen) ))
                        temp_fpen=startset%fpen
                        ALLOCATE(indrefset( size(startset%fpen) ))
                        call QsortC_ind(temp_fpen, indrefset)   
                  
 
                        ALLOCATE(child_points(size(startset%fpen)))
                        child_points=0d0                        
                        do j=1,size(startset%fpen)
                            indexj = REAL(j,KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))
                            child_points(indmin(j)) = &
                                REAL(child_points(indmin(j)),KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))  &
                                + opts1%localoptions%balance* indexj
                            child_points(indrefset(j)) = &
                                   REAL(child_points(indrefset(j)),KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) &
                                 + ( 1d0 - opts1%localoptions%balance)* indexj                       
                        end do
                        
                        DEALLOCATE(indrefset)             
                    
                        ALLOCATE(minimum(1) )
                        minimum = minval(child_points)
                        I = minloc(child_points)

                        ! THE SAME READ THE stage_2 GUARD STOPS, one branch
                        ! further in. child_points is sized from
                        ! size(startset%fpen) and X0 is taken from
                        ! startset%x(:,I(1)): with fpen and x of different
                        ! extents -- nothing in Refsettype ties them together --
                        ! minloc returns a legal index into one array and an
                        ! illegal one into the other, and an empty child_points
                        ! returns 0, which is one slot in front of both. The
                        ! index is checked against BOTH arrays before either is
                        ! indexed, and the incumbent is the fallback here as it
                        ! is everywhere else in this routine.
                        ! Nested, not one .AND.: the house rule, because
                        ! Fortran does not promise to short-circuit.
                        picked = .FALSE.
                        if (I(1) .GE. 1) then
                          if (I(1) .LE. size(startset%fpen)) then
                            if (I(1) .LE. size(startset%x, 2)) then
                                X0 = startset%x(:,I(1) )
                                F0 = startset%fpen( I(1) )
                                picked = .TRUE.
                            end if
                          end if
                        end if
                        if (.NOT. picked) then
                            ! 0 means "no parent to replace": the one value the
                            ! refset write at the end of this routine tests
                            ! I(1) against.
                            I(1) = 0
                            X0 = xbest
                            F0 = fbest(1)
                        end if

                    ELSE
                      !  PRINT *, "*****NO BALANCE"
                        ALLOCATE(temp_fpen( size(startset%fpen) ))
                        temp_fpen=startset%fpen
                        ALLOCATE(indrefset( size(startset%fpen) ))
                        call QsortC_ind(temp_fpen, indrefset)   
                        dismin = minval(dist,DIM=1)
                        
                        do j=1,size(startset%fpen)
                            IF ( dismin(indrefset(j)) .GT. opts1%localoptions%threshold_local ) THEN
                                I(1) = indrefset(j)
                                X0 = startset%x(:, I(1) )
                                F0 = startset%fpen( I(1) ) 
                                EXIT
                            END IF      
                        end do  
                        
                        DEALLOCATE(indrefset)  

                    END IF
                    
                    DEALLOCATE(dismin_save)
                    DEALLOCATE(dismin)                    
                    if ( F0 .EQ. MAX_DBL ) then
                        X0 = xbest
                        F0 = fbest(1)
                    end if
                !else
                !    X0 = xbest
                !    F0 = fbest(1)
                !end if
            end if
        end if 
        
        ! A LOCAL SEARCH FROM A POINT THAT IS NOT A COST IS A LOCAL SEARCH FROM
        ! NOTHING. Every fallback above starts from the incumbent, and the
        ! incumbent is INFINITE until the run evaluates something: on a rank
        ! whose initial population all failed -- the case the empty start set
        ! comes from in the first place -- the fallback hands the local solver
        ! HUGE as its objective value at a point nobody could evaluate. dhc
        ! and misqp then spend the whole local-search budget on refusals, and
        ! nl2sol overflows on the first difference. run_has_no_evaluable_point
        ! is the library's ONE definition of that condition (common_functions,
        ! also used by check_stopping_criteria and by the abort in
        ! parallelscattersearchfunctions); asking it here is what makes the
        ! fallback safe rather than merely in bounds.
        !
        ! What is skipped is the SEARCH, not the bookkeeping: the stage_1 ->
        ! stage_2 transition below still happens, because the stage was
        ! attempted, and so does the cleanup at the end of the routine. The
        ! initial_points history is inside the gate with the search -- a point
        ! the run never started from is not a start point.
        skip_local = run_has_no_evaluable_point(F0)

        ! THE BUDGET LEFT (saCeSS and COSHADE only). Their <maxevaluation> is the
        ! run's total over all ranks and no stop is tested inside a local search,
        ! so a search gets at most this rank's share of what is left,
        ! ceil((E - view) / W), rather than its whole <evalmax> -- whenever the
        ! share is the smaller, which is from the first search when E / W is
        ! below <evalmax> -- and none at all when the share is below what its
        ! solver runs with (ls_budget_search_cap, common_functions.f90; a cap of
        ! 0, NLopt's and misqp's "uncapped", is left alone). Only while
        ! ls_budget.c's count exchange is armed
        ! (budgetcountarmed: version 3 or 8, a finite <maxevaluation>, more than
        ! one rank); for every other method and every sequential run nothing here
        ! runs, cap_now stays cap_saved and the search is the one it was. The cap
        ! is changed for THIS call only and restored after it: evals_per_iter is
        ! persistent state with three writers, and the final refinement, which
        ! does not come through here, keeps its <evalmax>. The floors are the
        ! solvers' own: nl2sol's from localsolvers.c, misqp's from
        ! misqp_effective_eval_cap (asked with a cap of 1, which it lifts to the
        ! floor); every other solver runs with one evaluation. A skip is noted
        ! in ls_budget.c (budgetcountnotesearch), which is how COSHADE's
        ! roulette learns that the arm it drew did not run.
        cap_saved = local_solver_var%evals_per_iter
        cap_now = cap_saved
        budget_skip = .FALSE.
        if (.NOT. skip_local) then
            if (budgetcountarmed() .NE. 0) then
                min_evals = 1
                if ( opts1%localoptions%solver(1:12) .EQ. 'nl2sol.dn2gb' ) then
                    min_evals = lsnl2solminevals(common_vars%nvar, 1)
                else if ( opts1%localoptions%solver(1:12) .EQ. 'nl2sol.dn2fb' ) then
                    min_evals = lsnl2solminevals(common_vars%nvar, 0)
                else if ( opts1%localoptions%solver(1:5) .EQ. 'misqp' ) then
                    min_evals = misqp_effective_eval_cap(1, &
                        misqp_continuous_count(common_vars%nvar, problem1%int_var, problem1%bin_var))
                end if
                view = budgetcountsyncview(numeval)
                CALL ls_budget_search_cap(cap_saved, opts1%useroptions%maxeval, INT(view, C_LONG_LONG), &
                                          INT(budgetcountevaluating()), INT(min_evals, C_LONG_LONG), &
                                          cap_now, budget_skip)
                if (budget_skip .OR. (cap_now .NE. cap_saved)) then
                    budget_skip_flag = 0
                    if (budget_skip) budget_skip_flag = 1
                    CALL budgetcountnotesearch(budget_skip_flag, cap_saved, cap_now, view, &
                                               opts1%useroptions%maxeval)
                end if
                if (budget_skip) skip_local = .TRUE.
            end if
        end if

        if (.NOT. skip_local) then
        if ( opts1%useroptions%iterprint .eq. 1 ) then
            ! The shipped names are 'nl2sol.dn2gb' and 'nl2sol.dn2fb'. Fortran
            ! blank-pads the shorter operand of ==, so a comparison against
            ! 'nl2sol' matches NEITHER of them and this banner never printed.
            ! Compare the prefix, exactly as the dispatch in call_local_solver
            ! does (solver(1:12) there for the two nl2sol variants, solver(1:5)
            ! for misqp). Print-only: nothing downstream reads the branch.
            if ( opts1%localoptions%solver(1:6) .EQ. 'nl2sol' ) then
                write (*,*)  idp, "Call local solver: Nl2sol - INPUT: Initial point function value: [", f0, "]"
            else if ( opts1%localoptions%solver(1:5) .EQ. 'misqp' ) then
                write (*,*)  idp, "Call local solver: misqp - INPUT: Initial point function value: [", f0, "]"
            end if
#ifdef MPI2            
            CALL printlsinitlog( exp1, f0 )
#endif            
        end if
        
        X=X0
        
        CALL setentervalueess( exp1, fbest);
        CALL printverboselocaloutput(exp1, size(x0), X, f0, idp)
         
#ifdef TIMELOCAL     
#ifdef MPI2 
        cputime1 = calctimeMPI(exp1,time%starttime)
#else
        CALL SYSTEM_CLOCK(count_rate=clock_rate)
        CALL SYSTEM_CLOCK(count=clock_start)
#endif
#endif 
        
#ifndef MPI2
        WRITE (*, '(A33,F25.10)') 'Call to local solver. Input Fx:', f0        
#endif        
        last_evals = numeval 
        ! The capped cap for this call only (saCeSS and COSHADE, when the share of
        ! what is left is below it; equal to evals_per_iter otherwise, and then
        ! nothing is written).
        if (cap_now .NE. cap_saved) local_solver_var%evals_per_iter = cap_now
        CALL call_local_solver(problem1,exp1,opts1,fitnessfunction, x, fval,common_vars%NPROC,numeval,centercriteria, &
                        local_solver_var)
        if (cap_now .NE. cap_saved) local_solver_var%evals_per_iter = cap_saved

        nconst = problem1%ineq
        ! THE EVALUATION THAT ENDS THE SEARCH hands its result to the method: the
        ! run-time guard makes it even inside its reserve when it can end by
        ! <maxtime> (ls_budget.c, budget_global_exhausted). A search that ran into
        ! the end of the run used to lose its result here.
        CALL lsbudgetendofsearch()
        outfunct = ssm_evalfc(exp1,fitnessfunction,x,problem1, opts1, nconst, 0)
        ! A point the budget guard refused was never evaluated: it is not one.
        ! Same test as the eleven nfuneval sites in the eSS methods.
        if (outfunct%skipped .EQ. 0) numeval = numeval + 1
        fval = outfunct%value
         
#ifdef TIMELOCAL    
#ifdef MPI2
        time%localsolvertime = calctimeMPI(exp1,time%starttime)
        time%localsolvertime = time%localsolvertime - cputime1
#else        
        CALL SYSTEM_CLOCK(count=clock_stop)
        time%localsolvertime = time%localsolvertime + REAL(clock_stop-clock_start)/REAL(clock_rate)
#endif
#endif    
        CALL printverboselocaloutput2(exp1, fval,idp)
        CALL improvelocalsolver(exp1,fval,f0 )
        
        if ( opts1%useroptions%iterprint .eq. 1 ) then
            last_evals = numeval - last_evals
#ifdef MPI2               
            CALL printlsendlog( exp1, fval, time%localsolvertime, last_evals )
#else 
            WRITE (*, '(A31,F25.10)') 'Stop local solver. Output Fx:', fval  
#endif            
        end if
        
        

        if (.not. ALLOCATED(local_solver_var%initial_points) ) then 
            ALLOCATE(local_solver_var%initial_points(common_vars%nvar,1) )
            local_solver_var%initial_points(:,1) = X0
            ALLOCATE(local_solver_var%initial_points_values(1))
            local_solver_var%initial_points_values(1) = f0
        else 
            if (size(local_solver_var%initial_points_values) .LT.  (opts1%globaloptions%dim_refset)*100) then
                DIMEN = shape(local_solver_var%initial_points)
                ALLOCATE(new_initial_points(DIMEN(1), DIMEN(2) +1 ) )
                new_initial_points(:, 1:DIMEN(2)) = local_solver_var%initial_points
                new_initial_points(:, DIMEN(2) +1) = X0
                CALL MOVE_ALLOC(new_initial_points, local_solver_var%initial_points)
                
                ALLOCATE(new_initial_points_values(size(local_solver_var%initial_points_values)+1 ) )
                new_initial_points_values(1:size(local_solver_var%initial_points_values)) = local_solver_var%initial_points_values
                new_initial_points_values(size(local_solver_var%initial_points_values)+1) = F0
                CALL MOVE_ALLOC(new_initial_points_values, local_solver_var%initial_points_values)
                
            else
                DIMEN = shape(local_solver_var%initial_points)
                
                ALLOCATE( new_initial_points(DIMEN(1),DIMEN(2)))
                ! Copied from the history, not from the array that was just
                ! allocated: shifting new_initial_points into itself filled the
                ! oldest columns with whatever the allocation contained, and the
                ! diversity filter then measured distances against it. The block
                ! that does the same job for local_solutions gets this right.
                new_initial_points(:,1:DIMEN(2)-1) = &
                        local_solver_var%initial_points(:,2:DIMEN(2))
                new_initial_points(:,DIMEN(2)) = X0 
                CALL MOVE_ALLOC(new_initial_points, local_solver_var%initial_points)
                 

                ALLOCATE(new_initial_points_values(size(local_solver_var%initial_points_values)))
                new_initial_points_values(1:size(local_solver_var%initial_points_values)-1) = &
                                                                local_solver_var%initial_points_values(2:DIMEN(2))
                new_initial_points_values( size(local_solver_var%initial_points_values) ) = F0
                CALL MOVE_ALLOC(new_initial_points_values, local_solver_var%initial_points_values)

            end if
            sizelocal = size ( local_solver_var%initial_points_values )
        end if
        end if
        ! ^ closes the "the start point was evaluable" gate opened above the
        !   iterprint banner.

        ! OUTSIDE the gate: the stage was attempted whether or not there was
        ! anything to attempt it from, and leaving stage_1 set would make the
        ! next call take the stage_1 branch again for ever.
        if (local_solver_var%stage_1 .eq. 1) then
            local_solver_var%stage_1 = 0
            local_solver_var%stage_2 = 1
        end if

        if (.NOT. skip_local) then
        if ( (outfunct%include .eq. 1) .and. ( outfunct%pena .le. opts1%useroptions%tolc )) then
            if ( outfunct%value_penalty .lt. fbest(1) ) then 
                fbest(1) = outfunct%value_penalty 
                xbest = X
                if ( fbest(1) .lt. fbest_lastiter(1) ) then
                        if (.not. ALLOCATED(results%fbest) ) ALLOCATE(results%fbest(size(fbest)))
                        results%fbest(1)=fbest(1);
                        if (.not. ALLOCATED(results%xbest) ) ALLOCATE(results%xbest(size(xbest)))
                        results%xbest=xbest
                        results%numeval=numeval
                end if
            end if 
        end if
        
        
        if (outfunct%include .eq. 1) then
            ! Resolve the refset slot this local solution would replace. I(1) is
            ! the child it came from, and three paths reach here without setting
            ! it: bestx starting from xbest (which never allocated I at all), a
            ! negative balance finding no child above the threshold, and an empty
            ! childset, where minloc returns 0. Each of them indexed parent_index,
            ! and through it the refset, at an arbitrary offset. 0 now means "no
            ! parent": the solution is still kept as a local solution, it just
            ! displaces nobody.
            iparent = 0
            if (use_refset) then
                ! The start point came from the population, so I(1) IS the
                ! refset row -- elshade_local_filters.m:129-147 writes
                ! Refset(I,:). There is no parent to look up, and the
                ! population carries no parent_index to look it up in.
                if ((I(1) .GE. 1) .AND. (I(1) .LE. size(refset%fpen))) then
                    iparent = I(1)
                end if
            else if (ALLOCATED(childset%parent_index)) then
                if ((I(1) .GE. 1) .AND. (I(1) .LE. size(childset%parent_index))) then
                    iparent = childset%parent_index(I(1))
                    if ((iparent .LT. 1) .OR. (iparent .GT. size(refset%fpen))) iparent = 0
                end if
            end if
            if (ALLOCATED(local_solver_var%local_solutions)) then
                add_local=1
                CALL ssm_isdif2(outfunct%x,local_solver_var%local_solutions,1d-2,1,f11,ind11,ind12)
                sizelocal = size(local_solver_var%local_solutions_values)
                if (f11 .ge. 1d0 ) then 
                    add_local = 0
                end if
            else 
                add_local=1
            end if
          
            if ( add_local .eq. 1 ) then 
                 
                if (iparent .GE. 1) then
                if ( outfunct%value_penalty .LT. refset%fpen(iparent) ) then
#ifdef MPI2                       
                    CALL printlocalsolverinsert(exp1,outfunct%value_penalty,local_solver_var%local_solutions_values,&
                                 sizelocal, 1, outfunct%value_penalty, refset%fpen(iparent))
#endif                                 
                    refset%x(:,iparent) = outfunct%x
                    refset%f(iparent) = outfunct%value
                    refset%fpen(iparent) = outfunct%value_penalty
                    refset%penalty(iparent) = outfunct%pena
                    if (ALLOCATED (refset%nlc) ) refset%nlc(:,iparent) = outfunct%nlc
                    refset_change (iparent) = 0
                else
#ifdef MPI2                       
                    CALL printlocalsolverinsert(exp1, outfunct%value_penalty, local_solver_var%local_solutions_values, &
                                sizelocal, 0, outfunct%value_penalty, refset%fpen(iparent))
#endif                                
                end if
                end if
                
                if (.not. ALLOCATED(local_solver_var%local_solutions)) then
                    ALLOCATE(local_solver_var%local_solutions(common_vars%nvar,1))
                    local_solver_var%local_solutions(:,1) = outfunct%x
                    ALLOCATE(local_solver_var%local_solutions_values(1) )
                    local_solver_var%local_solutions_values(1) = outfunct%value_penalty
                else
                    if (size(local_solver_var%local_solutions_values) .LT. &
                                                                (opts1%globaloptions%dim_refset*100) ) then                        
                        DIMEN = shape( local_solver_var%local_solutions )
                        ALLOCATE( new_local_solutions(DIMEN(1),DIMEN(2)+1))
                        new_local_solutions(:,1:DIMEN(2)) = local_solver_var%local_solutions
                        new_local_solutions(:,DIMEN(2)+1) = outfunct%x
                        CALL MOVE_ALLOC(new_local_solutions, local_solver_var%local_solutions)
                    
                        ALLOCATE(new_local_solutions_values(size(local_solver_var%local_solutions_values)+1))
                        new_local_solutions_values(1:size(local_solver_var%local_solutions_values)) = &
                                                                                local_solver_var%local_solutions_values
                        new_local_solutions_values(size(local_solver_var%local_solutions_values)+1) = outfunct%value_penalty
                        CALL MOVE_ALLOC(new_local_solutions_values, local_solver_var%local_solutions_values)
 
                    else
                        DIMEN = shape( local_solver_var%local_solutions )
                        ALLOCATE( new_local_solutions(DIMEN(1),DIMEN(2)))
                        new_local_solutions(:,1:(DIMEN(2)-1)) = local_solver_var%local_solutions(:,2:DIMEN(2))
                        new_local_solutions(:,DIMEN(2)) = outfunct%x
                        CALL MOVE_ALLOC(new_local_solutions, local_solver_var%local_solutions)

                        ALLOCATE(new_local_solutions_values(size(local_solver_var%local_solutions_values)))
                        new_local_solutions_values(1:(size(local_solver_var%local_solutions_values)-1))= &
                                                                local_solver_var%local_solutions_values(2:DIMEN(2))
                        new_local_solutions_values(size(local_solver_var%local_solutions_values))= outfunct%value_penalty
                        CALL MOVE_ALLOC(new_local_solutions_values,local_solver_var%local_solutions_values)
                          
                    end if
                end if
            else
#ifdef MPI2                   
                if (iparent .GE. 1) then
                CALL printlocalsolverinsert(exp1,outfunct%value_penalty, local_solver_var%local_solutions_values, &
                                sizelocal, 0, outfunct%value_penalty, refset%fpen(iparent))
                end if
#endif                                
            end if
        end if
        end if
        ! ^ closes the second half of the "the start point was evaluable" gate.
        !   outfunct is untouched when the search was skipped, so the two tests
        !   above would read an INTEGER nobody assigned.

        if (ALLOCATED(minimum) ) DEALLOCATE(minimum)
        if (ALLOCATED(repmat) ) DEALLOCATE(repmat)
        if (ALLOCATED(local_init) ) DEALLOCATE(local_init)
        if (ALLOCATED(child_norm) ) DEALLOCATE(child_norm)
        if (ALLOCATED(local_init_norm) ) DEALLOCATE( local_init_norm)
        if (ALLOCATED(I) ) DEALLOCATE(I)
        if (ALLOCATED(X0) ) DEALLOCATE(X0)
        if (ALLOCATED(X) ) DEALLOCATE(X)
        if (ALLOCATED(new_initial_points) ) DEALLOCATE(new_initial_points)
        if (ALLOCATED(new_local_solutions) ) DEALLOCATE(new_local_solutions)
        if (ALLOCATED(dismin) ) DEALLOCATE(dismin)
        if (ALLOCATED(indmin) ) DEALLOCATE(indmin)
        if (ALLOCATED(dist) ) DEALLOCATE(dist)
        if (ALLOCATED(child_points) ) DEALLOCATE(child_points)
        if (ALLOCATED(ind11) ) DEALLOCATE(ind11)
        if (ALLOCATED(ind12) ) DEALLOCATE(ind12)
        if (ALLOCATED(temp_fpen) ) DEALLOCATE(temp_fpen)
        CALL destroy_outfuction(outfunct)
    
        if (opts1%localoptions%n2 .LE. 0)  then 
            opts1%localoptions%empty=1
        end if
    
    end if
    
    END SUBROUTINE ssm_local_filters
    



      
    
! ----------------------------------------------------------------------
! SUBROUTINE local_solver
! ----------------------------------------------------------------------    
    SUBROUTINE destroy_local_solver_vars(local_solver_var)
        TYPE(local_solver_help_vars), INTENT(INOUT) :: local_solver_var
        
        IF (ALLOCATED(local_solver_var%initial_points)) DEALLOCATE(local_solver_var%initial_points)
        IF (ALLOCATED(local_solver_var%initial_points_values)) DEALLOCATE(local_solver_var%initial_points_values)
        IF (ALLOCATED(local_solver_var%local_solutions)) DEALLOCATE(local_solver_var%local_solutions)
        IF (ALLOCATED(local_solver_var%local_solutions_values)) DEALLOCATE(local_solver_var%local_solutions_values)        
    END SUBROUTINE destroy_local_solver_vars
    
    
    
END MODULE localsolver
