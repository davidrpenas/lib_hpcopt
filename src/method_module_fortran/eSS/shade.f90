MODULE modshade
    USE iso_c_binding
    USE scattersearchtypes
    USE scattersearchfunctions
    USE localsolver
    USE parallelscattersearchfunctions
   
        
CONTAINS

    FUNCTION shade(exp1, fitnessfunction, results1, maxfunevals, ftarget) RESULT (outresult)
    
        ! Variable declarations
        USE common_functions
        USE qsort_module   
        IMPLICIT NONE
        TYPE(adapt_shade) :: adapt_st
        TYPE(time_ess) :: time
        TYPE(algorithm_common_vars) :: common_vars
        TYPE(local_solver_help_vars) :: local_solver_var

        TYPE(C_PTR), INTENT(INOUT) :: exp1, results1
        INTEGER (C_LONG), INTENT(INOUT) :: maxfunevals
        REAL (C_DOUBLE), INTENT(INOUT) :: ftarget
        TYPE(C_FUNPTR), INTENT(INOUT) :: fitnessfunction ! fobj

        INTEGER :: i, j, SIZE_CHILDSET, zz
        INTEGER, DIMENSION(:), ALLOCATABLE :: index_aux

        REAL(C_DOUBLE) :: cputime1
        ! 8-BYTE ON PURPOSE. gfortran's SYSTEM_CLOCK takes its resolution and its
        ! range from the kind of each argument: with default integers the count is
        ! CLOCK_MONOTONIC in milliseconds folded at 2^31, which wraps every 24.86
        ! days of the node's uptime, and a run that straddled the wrap timed itself
        ! backwards (cputime1 < 0: the <maxtime> stop, the convergence times,
        ! totaltime and shade's LPSR schedule broken). With 8-byte integers it is
        ! CLOCK_MONOTONIC in nanoseconds (count_rate 1e9 on gfortran 10.1), the
        ! clock the anytime record and the sequential guard read, and it does not
        ! wrap. All three must be 8-byte: the rate is reported for the kind of its
        ! own argument (validation/test_system_clock_main.c, block 1at).
        INTEGER(KIND=8) :: clock_rate, clock_start, clock_stop
        TYPE(opts) :: opts1, default1
        TYPE(problem) :: problem1
        TYPE(resultsf) :: results
        INTEGER :: state
        
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) ::  F02
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE :: xbest, fbest, fbest_lastiter
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE :: xl_log, xu_log

        TYPE(populations) :: pop
        INTEGER :: counter
      
        INTEGER, DIMENSION(:), ALLOCATABLE :: indvect
        INTEGER :: lb_p, auxsize
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE :: seed
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:,:), ALLOCATABLE :: new_comb
		REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: NAN
        INTEGER(C_INT) :: outresult
        REAL(C_DOUBLE) :: resultado
        REAL(C_DOUBLE) :: totaliter_dbl
		REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: local_flag
		! Whether the input configured a local solver. Decided once, before the
		! loop, and never re-read from opts1%localoptions%solver afterwards.
		LOGICAL :: solver_configured
		! Which roulette arm ran: 0 none, 1 the first solver, 2 the second.
		INTEGER :: roulette_arm
		! The name of that arm, for the log line.
		CHARACTER(LEN=20, KIND=C_CHAR) :: roulette_name
		! The two arms, from <local_solvers>: arm 1 is the first name (dhc in
		! the MATLAB reference), arm 2 the second (fmincon there). Nothing in
		! this kernel names a solver itself.
		CHARACTER(LEN=20, KIND=C_CHAR), DIMENSION(2) :: arm
		INTEGER :: n_arms
		! HPCOPT_SHADE_NP0 (experimental, src/method_module/shade_np0.c): an
		! initial population from the environment instead of 18*nvar.
		INTEGER(C_INT) :: hpcopt_shade_np0, np0_env, np0_set
		
		
        CALL setnan(NAN)

        CALL problem_specifications(exp1, problem1,opts1,common_vars%nvar,ftarget,maxfunevals) 

        CALL init_common_vars(exp1, common_vars, opts1)

        ! SHADE HAS ONE COMBINATION SCHEME: current-to-pbest/1 with an external
        ! archive. <combination> is an eSS option (1 hyper-rectangles, 2 linear
        ! path) and nothing in this kernel branches on it, but init_common_vars
        ! turns combination 2 into common_vars%nrand = 1 (scattersearchfunctions
        ! :288-292), and nrand is the row count everything downstream uses for a
        ! child: the temp buffer in update_candidateset_with_new_comb and
        ! reajustchild both size themselves with it. A value other than 1 or 2
        ! leaves nrand undefined outright. Force it, loudly, instead of running
        ! with nvar-long children described as 1-long ones.
        if (opts1%globaloptions%combination .NE. 1) then
            WRITE(*,'(A,I0,A)') "WARNING: <combination> ", opts1%globaloptions%combination, &
                " is an eSS option; shade has a single combination scheme. Using combination = 1."
            opts1%globaloptions%combination = 1
            common_vars%nrand = common_vars%nvar
        end if

        state = 2
        ! INIT VARS
        time%localsolvertime = 0.0
        time%timeparallel = 0.0
        
        ! INIT THE TIME VARS
        CALL SYSTEM_CLOCK(count_rate=clock_rate)
        CALL SYSTEM_CLOCK(count=clock_start)
        ! The anytime record (src/output/anytime.c) times its rows from this
        ! instant: cputime1, the time compared with <maxtime>, counts from here.
        CALL hpcopt_anytime_clock_start(exp1)
        ! CHECKBOUNDS: Check if bounds have the same dimension   
        CALL checkbounds(problem1,common_vars%status)
        !INIT BEST VARIABLES
        CALL initbestvars(problem1,xbest,fbest,common_vars%nvar)
        !INIT INT BIN VARIABLES
        CALL initintbinvars(problem1)
        ! INIT RANDOM GENERATOR
        CALL initrngrandomserial(exp1)

        ! CALC THE REFSET SIZE
        !CALL calc_dim_refset(opts1%globaloptions%dim_refset, common_vars%nvar, opts1%useroptions%iterprint,&
        !                                        common_vars%idp,common_vars%NPROC) 
        !opts1%globaloptions%dim_refset = MIN(100, common_vars%nvar*10);
		
		! HPCOPT_SHADE_NP0, EXPERIMENTAL: a population from the environment, read
		! once at setup (src/method_module/shade_np0.c) and said here, on stdout,
		! and in the logfile after initprintfile below. Unset, the eLSHADE+ rule.
		np0_env = 0
		np0_set = hpcopt_shade_np0(np0_env)
		if (np0_set .NE. 0) then
			opts1%globaloptions%dim_refset = np0_env
			WRITE(*,'(A,I0,A)') "NP0 = ", np0_env, " (HPCOPT_SHADE_NP0)"
		else
		opts1%globaloptions%dim_refset = 18 * common_vars%nvar
		end if
		
        opts1%globaloptions%ndiverse = opts1%globaloptions%dim_refset

        ! CALC THE NDIVERSE SIZE        
        CALL calc_ndiverse(opts1%globaloptions%ndiverse, common_vars%nvar, opts1%useroptions%iterprint,common_vars%idp)
        ! INITIALIZATION OF LOCAL SOLVER
        CALL initlocalsolvervarsess(exp1)
        ! OUTPUT VARS INITIALIZATION
        CALL initoutputvars(exp1)
        ! ENABLE DISTRIBUTED CRITERIA
        CALL setdistcriteria(exp1,0)
        
        if (opts1%globaloptions%ndiverse < opts1%globaloptions%dim_refset) then
            opts1%globaloptions%ndiverse = opts1%globaloptions%dim_refset
        end if

        ! INIT LOCAL OPTIONS
        CALL initlocaloptions(opts1) 
        ! Where this run's local solver comes from. Without it the roulette
        ! below is invisible: a run configured with <solver> and a run
        ! configured with none produce the same log, and the local searches in
        ! logfile_id* carry no solver name.
        ! Decided ONCE, here, and never read from opts1%localoptions%solver again:
        ! the roulette writes its own pick into that same field, so from its first
        ! draw onwards a run that configured no solver looked configured and took
        ! the configured-solver arm for the rest of the run. Measured 2026-09-12 on
        ! the sequential build: 826 local searches, one single roulette draw.
        solver_configured = solver_is_configured(opts1%localoptions%solver)
        ! The pair the roulette draws between comes from <local_solvers>; the
        ! parser already refused anything but two whitelisted names, so here it
        ! is either there (2) or absent (0). A run with the local search on and
        ! neither a <solver> nor the pair has nothing to run: refused, not
        ! defaulted.
        n_arms = local_solver_pair(opts1%localoptions%local_solvers, arm(1), arm(2))
        if ((opts1%localoptions%empty .eq. 0) .AND. (.NOT. solver_configured) .AND. (n_arms .NE. 2)) then
            WRITE(*,'(A)') "*	ERROR[13]: shade: <solver> is empty and <local_solvers> is missing:"// &
                " the roulette has no arms"
            STOP 13
        end if
        if (opts1%localoptions%empty .eq. 0) then
            if (solver_configured) then
                WRITE(*,'(A)') "Local solver: "// &
                    opts1%localoptions%solver(1:solver_name_len(opts1%localoptions%solver))//" (configured)"
            else
                WRITE(*,'(A)') "Local solver: roulette over "//TRIM(arm(1))//" / "//TRIM(arm(2))
            end if
        end if
        ! INIT INEQUALITY CONSTRAINTS
        CALL init_inequality_constraints(problem1%neq, problem1%CL, problem1%CU)
        problem1%ineq = problem1%neq + problem1%ineq
        ! CALC CONST NUMBER
        CALL calcnconst(problem1,common_vars%nconst) 
        ! CHECK OUTPUT OBJECTIVE FUNCTION
        CALL check_output_obj_funct(problem1, opts1,common_vars%status, common_vars%nconst)

        ! THE SAMPLING BOX. xl_log/xu_log are where the generators draw new
        ! points: the log box of a variable sampled in log scale, [lb, ub] for the
        ! rest (src/method_module/sampling_space.c). Every point that exists is in
        ! the method's coordinates -- natural, or with <log_search> 1 the sampling
        ! space itself, whose box problem1%XL/XU then is (chargebounds); nothing
        ! but the generators reads these two.
        ALLOCATE(xl_log(size(problem1%XL)))
        ALLOCATE(xu_log(size(problem1%XU)))
        CALL hpcopt_sampling_box(exp1, xl_log, xu_log, common_vars%nvar)

        
        CALL build_aux_local_search(problem1,local_solver_var, opts1, exp1)

        !Initialize variables
        local_solver_var%stage_1=1
        local_solver_var%n_minimum = 0;
        if (opts1%localoptions%empty .eq. 0) local_solver_var%n_critical = opts1%localoptions%n1



        CALL calc_init_solt_and_refset_global_seq(opts1,exp1,pop,common_vars,xl_log,xu_log,&
                                                                   problem1,fitnessfunction,fbest(1))

        !Check best value in refset
      ! THE REFERENCE SET CAN BE EMPTY. create_refset returns one of length
      ! zero whenever the run-time budget guard has latched or the run
      ! already holds an incumbent (scattersearchfunctions.f90), and the
      ! cooperative migration resizes it again while the run is going. The
      ! lines below read member 1: on a zero-length allocation that is a read
      ! past the end, and what came back was 0.0 -- a cost below every
      ! positive <vtr>, so the run announced a target reached having
      ! evaluated nothing. Left alone, fbest keeps the value it already has,
      ! which is what the rest of the library means by no answer yet.
      ! Nested, not one .AND.: Fortran does not promise to stop at a false
      ! left operand, so size() would run on the master rank too.
        if (size(pop%refset%fpen) .GE. 1) then
            CALL sort_refset(pop%refset,opts1, indvect)
            xbest=pop%refset%x(:,1)
            fbest=pop%refset%fpen(1)
            CALL check_best_value(pop%refset, opts1, xbest, fbest )
        end if
        ! A <vtr> the initial best already meets stops the run at its first
        ! check; say so (structure_paralleltestbed.c). Nothing else changes.
        CALL vtrmetatstart(exp1, fbest(1))

        common_vars%iter = 0
        if (opts1%useroptions%iterprint .eq. 1) then
            CALL SYSTEM_CLOCK(count=clock_stop)
            cputime1 = REAL(clock_stop-clock_start)/REAL(clock_rate)
            WRITE(*, '(A25, I10, A6, D40.30, A10, E15.4, A8, E15.4)') "Initial Pop: NFunEvals: ", common_vars%nfuneval, &
            " Bestf: ", fbest(1), &
            " CPUTime: ", cputime1, " fbest: ", variance_vector(fbest)
            
        end if
        
        CALL create_results(results, opts1, xbest, fbest, common_vars%nfuneval, cputime1, common_vars%nvar)
        
        
        ALLOCATE(pop%refset_change(opts1%globaloptions%dim_refset))
        pop%refset_change = 0

        ! create_combination_scheme_ess is NOT called here. It fills the eSS
        ! combination scheme -- the pair table, ppp, the hyper-rectangle bounds
        ! -- and shade reads none of it: combine_shade builds every child from
        ! current-to-pbest/1. It still cost a nchoosek(NP,2) allocation of about
        ! 35 MB at the B2 refset size, once per run, freed unread. coshade keeps
        ! its call because it hands ess_comm on to adapt_slave.
        local_solver_var%use_bestx = 0
       
        F02 = fbest(1)
        if (opts1%useroptions%iterprint .eq. 1 ) then
            CALL SYSTEM_CLOCK(count=clock_stop)
            cputime1 = REAL(clock_stop-clock_start)/REAL(clock_rate)
            common_vars%idp=0
            CALL initprintfile(exp1, F02, common_vars%parallel, common_vars%idp, cputime1, common_vars%nfuneval,0)                
        endif  
        ! The NP0 line in the logfile too (output.c), when the override applies.
        if (np0_set .NE. 0) CALL printshadenp0(exp1, np0_env)

        ! Init adaptive settings
        CALL create_adapt_vars(adapt_st, opts1%globaloptions%dim_refset)
        
        ! Algorithm main loop
        do while (common_vars%fin .eq. 0)
            
                        
            CALL sort_refset(pop%refset,opts1, indvect)
            pop%refset_change = pop%refset_change(indvect)


            SIZE_CHILDSET = REAL(opts1%globaloptions%dim_refset,&
                                        KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))
            
            CALL create_childset ( pop%childset, common_vars%nvar, SIZE_CHILDSET, common_vars%nconst )  
  

            counter = 1
            if (.not.ALLOCATED(pop%members_update)) then
                ALLOCATE(pop%members_update(opts1%globaloptions%dim_refset))
                pop%members_update =  1
            end if

            CALL create_candidate(pop%candidateset, pop%refset)
            if (.not.ALLOCATED(pop%candidate_update)) then
                ALLOCATE(pop%candidate_update(opts1%globaloptions%dim_refset))
                pop%candidate_update = 0
            end if

            CALL combine_shade(exp1,opts1,common_vars,pop,new_comb, adapt_st, problem1%XL, problem1%XU, state)

                     
            ALLOCATE(index_aux(opts1%globaloptions%dim_refset))
            index_aux = (/(zz, zz = 1, opts1%globaloptions%dim_refset)/)



            CALL eval_solution(exp1,opts1,common_vars,SIZE_CHILDSET,pop,&
                                        fitnessfunction,problem1,0,counter,new_comb,index_aux)      

!            print *, "pop%members_to_update", pop%members_to_update
!            print *, "eval_solution end"

            DEALLOCATE(index_aux)
          
            !CALL reajustchild(pop%childset, counter, common_vars%nvar,  common_vars%nconst)
            
            
            ALLOCATE(pop%members_to_update(size(pop%candidate_update)))
            pop%members_to_update = pop%members_to_update * 0
            CALL index_of_ones(pop%candidate_update, pop%members_to_update)
            CALL reajust_index(pop%members_to_update)
       
!----------------------------------------------------------------------------------------------------------------------------------
! UPDATE  MEMORY           
!----------------------------------------------------------------------------------------------------------------------------------                     
!            print *, "apply_update_solution_adapt start"

             CALL apply_update_solution_adapt( exp1, pop%members_to_update, pop%refset, pop%candidateset, &
								adapt_st, common_vars%nvar  )

!            print *, "apply_update_solution_adapt finish"

!----------------------------------------------------------------------------------------------------------------------------------

           if (ALLOCATED(pop%members_to_update)) then
                do i = 1, size(pop%members_to_update)

                    if (pop%refset%fpen(pop%members_to_update(i)) .GT. pop%candidateset%fpen(pop%members_to_update(i))) then  
                        pop%refset%x(:,pop%members_to_update(i)) = pop%candidateset%x(:,pop%members_to_update(i))
                        pop%refset%f(pop%members_to_update(i)) = pop%candidateset%f(pop%members_to_update(i))
                        pop%refset%fpen(pop%members_to_update(i)) = pop%candidateset%fpen(pop%members_to_update(i))
                        pop%refset%penalty(pop%members_to_update(i)) = pop%candidateset%penalty(pop%members_to_update(i))
                        if (common_vars%nconst .GT. 0) then
                           pop%refset%nlc(:,pop%members_to_update(i)) = pop%candidateset%nlc(:,pop%members_to_update(i))
                        end if
                    end if
                end do
            end if 

!----------------------------------------------------------------------------------------------------------------------------------
! CHECK  STOPPING CRITERIA           
!----------------------------------------------------------------------------------------------------------------------------------             
            if ( .not. ALLOCATED(fbest_lastiter) ) then
                ALLOCATE(fbest_lastiter(size(fbest)))
            end if
            fbest_lastiter=fbest
            CALL SYSTEM_CLOCK(count=clock_stop)
            cputime1 = REAL(clock_stop-clock_start)/REAL(clock_rate)                 
            CALL select_better_solution(results, opts1, pop%refset, xbest, fbest, &
                                        local_solver_var%use_bestx, common_vars%nfuneval,cputime1, common_vars%fin, exp1) 

    
            CALL printiteration(exp1, common_vars%iter, fbest(1), common_vars%nfuneval, cputime1) 
            ! /convergence in the HDF5 file is fed only by savehdf5point. sacess had
            ! 5 of these calls, coshade/shade/shade2 none: their results.h5 came out
            ! with the group present and 0 rows, so the HDF5 could not replace the
            ! CSVs for those methods. Placed at the same points as in sacess.f90:
            ! after select_better_solution (the iteration best) and after
            ! finalize_algorithm (the final one).
            CALL savehdf5point(exp1, fbest(1), xbest, common_vars%nvar, common_vars%nfuneval, cputime1)
            common_vars%fin = check_stopping_criteria (problem1, opts1, cputime1, common_vars%stopoptimization, &
                                                                  fbest, common_vars%nfuneval)                
!----------------------------------------------------------------------------------------------------------------------------------
  

            common_vars%iter=common_vars%iter+1
            local_solver_var%n_minimum=local_solver_var%n_minimum+1
            call cpu_time(cputime1) 

            if (opts1%useroptions%iterprint .eq. 1) then
                WRITE(*, '(A13, I10, A6, I10, A9, D40.30, A12, f9.2, A12, E15.4,A5, E15.4)') "Iterations: ", &
                common_vars%iter, " NFunEvals: ",&
                common_vars%nfuneval, & 
                " Bestf: ", fbest(1), &
                " CPUTime: ", cputime1, &
                " variance: ", variance_vector(pop%refset%fpen), &
                " VTR", problem1%vtr
            end if

            CALL update_refset_change(pop%members_update, pop%refset_change)  
   
            !CALL remove_possible_stuck_members_in_refset(problem1, opts1, exp1, fitnessfunction, common_vars%nconst, &
            !            pop%refset, pop%refset_change,common_vars%nfuneval, common_vars%nvar, xl_log, xu_log )

            CALL check_the_improvement_of_fbest(results, opts1, fbest, xbest, fbest_lastiter, common_vars%nreset, &
                        cputime1, common_vars%fin, common_vars%nfuneval)

			! -------------------------------------------------------------------------
			! LOCAL SOLVER SELECTION
			! -------------------------------------------------------------------------
			! D-B: the <solver> the input configured is the one that runs. The
			! roulette below is the fallback for a run that configured none; it used
			! to overwrite opts1%localoptions%solver on EVERY trigger, so <solver>
			! was inert in shade and no shade result could be attributed to a local
			! solver. The roulette below now adapts its weights to the improvement
			! each arm produces (task 10.3); the configured-solver arm never reads
			! them, because a configured solver leaves nothing to choose.
			! solver_is_configured, not LEN_TRIM: an absent <solver> reaches Fortran
			! as a NUL in byte 1, whose LEN_TRIM is 1, not 0.
			! -------------------------------------------------------------------------
			! The trailing .TRUE. is from_refset: the local search starts from the
			! POPULATION, as eLSHADE+ does (elshade_local_filters.m:4-45), and its
			! result goes back into the member it started from (:129-147). Without
			! it ssm_local_filters ranks pop%childset -- the trial vectors of the
			! generation that has just been through selection, most of which lost
			! to their parents -- so shade handed the local solver a rejected child.
			! pop%childset is still passed, because that is what the eSS variants
			! rank; passing the same set in both slots would alias two INTENT(INOUT)
			! dummies.
			if (( opts1%localoptions%empty .eq. 0 ) .and. (common_vars%fin .eq. 0)) then
				if (local_solver_var%n_minimum .ge. local_solver_var%n_critical) then
					
					if (solver_configured) then
						! bestx was ignored here as well, unlike every other eSS variant:
						! with <bestx> set, the local search starts from xbest and only
						! once select_better_solution has raised use_bestx.
						if (opts1%localoptions%bestx .gt. 0) then
							if (local_solver_var%use_bestx .gt. 0) then
								CALL ssm_local_filters(exp1, problem1, fitnessfunction, opts1, local_solver_var, common_vars, results, time, &
										pop%childset, xbest, fbest, common_vars%nfuneval, fbest_lastiter, pop%refset, pop%refset_change, 0, .TRUE.)
							end if
						else
							CALL ssm_local_filters(exp1, problem1, fitnessfunction, opts1, local_solver_var, common_vars, results, time, &
										pop%childset, xbest, fbest, common_vars%nfuneval, fbest_lastiter, pop%refset, pop%refset_change, 0, .TRUE.)
						end if
						
					else
						! ---------------- ROULETTE WHEEL (no <solver> given) --------------
						! <bestx> is honoured only in the configured-solver arm above; this arm
						! calls ssm_local_filters regardless of it, as eLSHADE+ does: MATLAB has
						! no bestx switch on this path either.
						! 1. The weights. Both arms start at 1/3 (eLSHADEplus.m:513-514) and the
						! arm that runs is re-weighted below by the improvement it produced. That
						! adaptation is the "+" of eLSHADE+ and it was absent: w1 and w2 were 1/3
						! constants reassigned on every trigger, so a solver that never improved
						! fbest kept a third of the local calls for the whole run and a solver
						! that improved every time never got more. They live in local_solver_var
						! so that they survive the iteration.
						! 2. Spin the roulette wheel
						local_flag = RETURN_RANDOM_NUMBER(exp1)
						! The cost the local search has to beat, read before the call:
						! ssm_local_filters overwrites fbest(1) in place the moment the local
						! solution is better (localsolver.f90:710-711), so on return fbest(1) is
						! already the result of this local search.
						local_solver_var%fbest_before = fbest(1)
						roulette_arm = 0
						
						if (local_flag < local_solver_var%w1) then
							! Option 1: the first name of <local_solvers> (dhc in eLSHADE+)
							opts1%localoptions%solver = arm(1)
							CALL ssm_local_filters(exp1, problem1, fitnessfunction, opts1, local_solver_var, common_vars, results, time, &
										pop%childset, xbest, fbest, common_vars%nfuneval, fbest_lastiter, pop%refset, pop%refset_change, 0, .TRUE.)
							CALL shade_update_roulette_weight(local_solver_var%w1, &
										local_solver_var%fbest_before, fbest(1))
							roulette_arm = 1
							
						else if (local_flag > (REAL(1.0, KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) &
										- local_solver_var%w2)) then
							! Option 2: the second name of <local_solvers> (fmincon in eLSHADE+)
							opts1%localoptions%solver = arm(2)
							CALL ssm_local_filters(exp1, problem1, fitnessfunction, opts1, local_solver_var, common_vars, results, time, &
										pop%childset, xbest, fbest, common_vars%nfuneval, fbest_lastiter, pop%refset, pop%refset_change, 0, .TRUE.)
							CALL shade_update_roulette_weight(local_solver_var%w2, &
										local_solver_var%fbest_before, fbest(1))
							roulette_arm = 2
							
						else
							! Option 3: Do nothing (skip the Local Solver to save function evaluations)
							! Enters here if the random number falls in the middle (e.g., between 0.33 and 0.66)
							! No arm ran, so no weight changes. MATLAB renormalises on this path
							! too, but with both weights unchanged and their sum already <= 1 the
							! renormalisation is a no-op, so skipping it is the same computation.
							
						end if
						
						if (roulette_arm .gt. 0) then
							! eLSHADEplus.m:828-832. The roulette reads w1 and 1-w2 as thresholds on
							! one draw, so a sum over 1 makes the two arms overlap: at w1 = w2 = 0.9
							! the second threshold, 0.1, sits below the first and 80% of the draw
							! belongs to both. The division keeps their ratio and leaves the rest of
							! the draw to the skip branch.
							CALL shade_normalise_weights(local_solver_var%w1, local_solver_var%w2)
						end if
						! One line per trigger, naming the arm that ran -- or the skip, which is
						! a third of the draw at the seed and more once an arm decays to the
						! floor. Without the name the log shows the weights moving but not which
						! solver moved them, and the two arms are whatever <local_solvers>
						! named, in that order.
						if (opts1%useroptions%iterprint .eq. 1) then
							if (roulette_arm .eq. 1) then
								roulette_name = arm(1)
							else if (roulette_arm .eq. 2) then
								roulette_name = arm(2)
							else
								roulette_name = "skip"
							end if
							WRITE(*,'(A,A,A,A,A,F7.4,A,A,A,F7.4)') "Roulette: ran=", TRIM(roulette_name), &
									" w_", TRIM(arm(1)), "=", local_solver_var%w1, &
									" w_", TRIM(arm(2)), "=", local_solver_var%w2
						end if
					end if
					
					! 3. Always reset the counter to wait for n_critical again.
					! Reset once per trigger, whichever branch ran; the cadence does not
					! depend on how the solver was chosen.
					local_solver_var%n_minimum = 0
					
				end if
			end if
			! -------------------------------------------------------------------------

            fbest_lastiter=fbest
            
            ! check the stopping criteria    
            CALL SYSTEM_CLOCK(count=clock_stop)
            cputime1 = REAL(clock_stop-clock_start)/REAL(clock_rate)  
            common_vars%fin = check_stopping_criteria (problem1, opts1, cputime1, common_vars%stopoptimization, &
                                                                                                fbest, common_vars%nfuneval)

            ! THE FINAL REFINEMENT NEEDS A SOLVER NAME (coshade fix ab055c0, ported).
            ! With an empty <solver> the field is only written by the roulette when
            ! an arm runs, so a run whose roulette never fired -- a budget shorter
            ! than the first trigger, or B1 at 3 h -- reached finalize_algorithm
            ! with an empty name: "local solver not dispatched", STOP 13, and no
            ! results.h5. Name the arm the roulette trusts more; on a tie the first
            ! name, the derivative-free one in the MATLAB order. Only with the
            ! pair: without it the local search was off, and there is nothing to
            ! refine with.
            if ((common_vars%fin .GT. 0) .AND. (.NOT. solver_is_configured(opts1%localoptions%solver)) &
                .AND. (n_arms .EQ. 2)) then
                if (local_solver_var%w1 .GE. local_solver_var%w2) then
                    opts1%localoptions%solver = arm(1)
                else
                    opts1%localoptions%solver = arm(2)
                end if
            end if
            CALL finalize_algorithm(exp1,problem1,results,opts1,fitnessfunction,pop%refset,xbest,fbest,common_vars%fin, &
                                                                                        common_vars%nfuneval, common_vars%NPROC, &
                                                  cputime1, common_vars%nconst, common_vars%nvar, local_solver_var,common_vars%idp)
            
            
            if (opts1%useroptions%iterprint .eq. 1 ) then
                CALL SYSTEM_CLOCK(count=clock_stop)
                cputime1 = REAL(clock_stop-clock_start)/REAL(clock_rate)
                CALL printiteration(exp1, common_vars%iter, fbest(1), common_vars%nfuneval, cputime1) 
            endif            
           
            CALL addlocalscounteress(exp1)
            if (common_vars%fin > 0) then
                if (opts1%useroptions%iterprint .eq. 1 ) then
                    CALL SYSTEM_CLOCK(count=clock_stop)
                    cputime1 = REAL(clock_stop-clock_start)/REAL(clock_rate)
                endif
                CALL printiteration(exp1, common_vars%iter, fbest(1), common_vars%nfuneval,cputime1)
                CALL savehdf5point(exp1, fbest(1), xbest, common_vars%nvar, common_vars%nfuneval, cputime1)
            end if
            

            CALL destroy_refsettype(pop%candidateset)
            CALL destroy_refsettype(pop%childset)
            !if (ALLOCATED(pop%parents_index1)) DEALLOCATE(pop%parents_index1)
            !if (ALLOCATED(pop%parents_index2)) DEALLOCATE(pop%parents_index2)

            if (ALLOCATED(pop%candidate_update)) DEALLOCATE(pop%candidate_update)
            if (ALLOCATED(pop%members_update)) DEALLOCATE(pop%members_update)
            if (ALLOCATED(new_comb))  DEALLOCATE(new_comb)
            if (ALLOCATED(pop%members_to_update))  DEALLOCATE(pop%members_to_update)

!----------------------------------------------------------------------------------------------------------------------------------
! CHECK  ADAPT           
!----------------------------------------------------------------------------------------------------------------------------------   
            CALL uptade_adaptive_scheme(exp1, adapt_st)
!---------------------------------------------------------------------------------------------------------------------------------
! REDUCE POPULATION
!----------------------------------------------------------------------------------------------------------------------------------   
            CALL SYSTEM_CLOCK(count=clock_stop)
            cputime1 = REAL(clock_stop-clock_start)/REAL(clock_rate)

            CALL decrease_population(exp1, adapt_st, pop, common_vars, opts1, cputime1)
!---------------------------------------------------------------------------------------------------------------------------------

        end do

        ! A <vtr> of 0 or more that a negative cost met during the run ended it
        ! there; say so (structure_paralleltestbed.c). Nothing else changes.
        CALL vtrmetatend(exp1, fbest(1), common_vars%fin)

        ! SUBROUTINE DESTROY_PROBLEMS
        outresult = 1
        CALL SYSTEM_CLOCK(count=clock_stop)
        cputime1 = REAL(clock_stop-clock_start)/REAL(clock_rate)  
        results%timetotal = REAL(cputime1,KIND=C_DOUBLE)
        resultado = fbest(1)
        
        
        CALL seed_recount(exp1, common_vars%idp)

        
        ! The eighth argument of updateresultsess_ is timevtr, the time at which
        ! the target was reached, and it lands in result.time_vtr_value, which
        ! printresults_end reports as TOTAL TIME TO REACH VTR and compares against
        ! DBL_MAX to print "not reach". Every MPI method records that time with
        ! printcheckvtr, reduces it into results%totalvtr and passes totalvtr; the
        ! two sequential methods passed results%time instead, which create_results
        ! fills with the wall clock of the last refset improvement. A run that
        ! never met the target therefore reported a plausible-looking time for
        ! reaching it. Follow the MPI methods: record timevtr (INF until the
        ! target is met, from create_results), and with one process the reduction
        ! into totalvtr is the identity.
        !
        ! ONE DIFFERENCE FROM THE MPI METHODS REMAINS, and it is in the sampling
        ! rather than in the value: they call printcheckvtr inside the loop, so
        ! the time they record is the time of the iteration that crossed the
        ! target; this call is after the loop, so the time recorded is the time
        ! the loop ENDED -- within one iteration of the crossing, never before
        ! it. For a run that stops on the target the two agree; for one that
        ! crosses it and then stops on time or evaluations the sequential figure
        ! is late by the remaining iterations.
        CALL printcheckvtr(exp1, fbest(1), common_vars%nfuneval, cputime1, results%timevtr)
        results%totalvtr = results%timevtr

        totaliter_dbl = REAL(common_vars%iter, KIND=C_DOUBLE)
        CALL updateresultsess(exp1, results1, results%timetotal, common_vars%nfuneval, fbest(1), xbest, &
                                                                        totaliter_dbl, results%totalvtr)
        CALL settotaltime(results1, results%timetotal)
        CALL setlocalsolvertime(results1, time%localsolvertime)

        ! Free memory
        CALL destroy_opts(opts1)
        CALL destroy_opts(default1)
        CALL destroy_problem(problem1)

        
        if (ALLOCATED(xl_log)) DEALLOCATE(xl_log)
        if (ALLOCATED(xu_log)) DEALLOCATE(xu_log)   
        if (ALLOCATED(pop%solutions)) DEALLOCATE(pop%solutions)

        ! No deallocate_scheme_ess: the scheme is not built here any more.

        if (ALLOCATED(indvect)) DEALLOCATE(indvect)
        if (ALLOCATED(pop%refset_change)) DEALLOCATE(pop%refset_change)
        if (ALLOCATED(opts1%localoptions%finish)) DEALLOCATE(opts1%localoptions%finish)
        if (ALLOCATED(xbest)) DEALLOCATE(xbest)
        if (ALLOCATED(fbest)) DEALLOCATE(fbest)
        if (ALLOCATED(fbest_lastiter)) DEALLOCATE(fbest_lastiter)     
        
        CALL destroy_adapt_vars(adapt_st)
        CALL destroy_local_solver_vars(local_solver_var)     
        CALL destroy_refsettype(pop%solutionset)
        CALL destroy_resultsf(results)


    END FUNCTION shade


! the refset is sorted
    SUBROUTINE create_adapt_vars(adapt_st, size_pop)
        USE common_functions, ONLY: shade_derived_sizes
        IMPLICIT NONE
        TYPE(adapt_shade), INTENT(INOUT) :: adapt_st
        INTEGER, INTENT(IN) :: size_pop
        INTEGER :: i
        INTEGER :: memory_size, pbest_size, archive_size

        ! print *, "create_adapt_vars init"

        ! H, p-best size and archive bound, as eLSHADE+ derives them from NP.
        CALL shade_derived_sizes(size_pop, memory_size, pbest_size, archive_size)

        adapt_st%size_memory_adapt = memory_size
        adapt_st%pbest_size  = pbest_size

        ALLOCATE(adapt_st%memory_cr(adapt_st%size_memory_adapt))
        ALLOCATE(adapt_st%memory_f(adapt_st%size_memory_adapt))
        ALLOCATE(adapt_st%cr_list(size_pop))
        ALLOCATE(adapt_st%f_list(size_pop))

        do i = 1, adapt_st%size_memory_adapt
                    adapt_st%memory_cr(i) = REAL(0.5, KIND=SELECTED_REAL_KIND(P=PRECISION_D, R=RANGE_D))
                    adapt_st%memory_f(i) = REAL(0.5,KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))
        end do

        adapt_st%CR_MAX = REAL(1.0,KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))
        adapt_st%CR_MIN = REAL(0.0,KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))
        adapt_st%F_MAX =  REAL(1.0,KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))
        adapt_st%F_MIN =  REAL(0.0,KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))

        adapt_st%pos_memory = 0
        ! Like coshade: the success lists of the first generation are appended
        ! from index pos_success + 1, so a garbage value here puts the first
        ! successes behind uninitialised slots that uptade_adaptive_scheme then
        ! averages into MF and MCR.
        adapt_st%pos_success = 0
        adapt_st%sigma = REAL(0.1,KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))

        ! print *, "create_adapt_vars end"
        ! ARCHIVE
        adapt_st%bool_archive = 1
        if (adapt_st%bool_archive .EQ. 1) then
            adapt_st%current_size_archive = 0
            adapt_st%size_archive = archive_size
            adapt_st%max_population = size_pop
        end if

    END SUBROUTINE create_adapt_vars

    SUBROUTINE destroy_adapt_vars(adapt_st)
        IMPLICIT NONE
        TYPE(adapt_shade), INTENT(INOUT) :: adapt_st

        ! Everything create_adapt_vars and the generation loop allocate. The
        ! archive was not on the list, the three success lists were not either,
        ! and the four DEALLOCATEs were unconditional, so the routine aborted on
        ! any state it had not itself created -- which is why shade never called
        ! it. gfortran does free the components when the local adapt_st goes out
        ! of scope, so this is not a leak; it is the release point symmetric
        ! with create_adapt_vars, and what the unit test drives.
        if (ALLOCATED(adapt_st%weight_vector)) DEALLOCATE(adapt_st%weight_vector)
        if (ALLOCATED(adapt_st%success_cr))    DEALLOCATE(adapt_st%success_cr)
        if (ALLOCATED(adapt_st%success_f))     DEALLOCATE(adapt_st%success_f)
        if (ALLOCATED(adapt_st%memory_cr))     DEALLOCATE(adapt_st%memory_cr)
        if (ALLOCATED(adapt_st%memory_f))      DEALLOCATE(adapt_st%memory_f)
        if (ALLOCATED(adapt_st%cr_list))       DEALLOCATE(adapt_st%cr_list)
        if (ALLOCATED(adapt_st%f_list))        DEALLOCATE(adapt_st%f_list)
        if (ALLOCATED(adapt_st%archive))       DEALLOCATE(adapt_st%archive)
        adapt_st%current_size_archive = 0

    END SUBROUTINE destroy_adapt_vars


        SUBROUTINE calc_CR_F(exp1, opts1, adapt_st, cr, f)
                IMPLICIT NONE
                TYPE(C_PTR), INTENT(INOUT) :: exp1
                TYPE(opts),INTENT(IN) :: opts1
                TYPE(adapt_shade), INTENT(INOUT) :: adapt_st
                REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), INTENT(INOUT) :: cr, f
                INTEGER :: rand_pos
                REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: mu_f, mu_cr

                rand_pos = rand_index(RETURN_RANDOM_NUMBER(exp1), adapt_st%size_memory_adapt)


                mu_f = adapt_st%memory_f(rand_pos)
                mu_cr = adapt_st%memory_cr(rand_pos)


                IF (mu_cr .EQ. -1) THEN 
                        cr = adapt_st%CR_MIN
                ELSE
                    cr = RETURN_RANDOM_GAUSS(exp1, mu_cr, adapt_st%sigma)
                    if (cr .GT. adapt_st%CR_MAX) cr = adapt_st%CR_MAX
                    if (cr .LT. adapt_st%CR_MIN) cr = adapt_st%CR_MIN
                END IF

                f = REAL(adapt_st%F_MIN,KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))

                do while (f .LE. adapt_st%F_MIN)
                        f = RETURN_RANDOM_CAUCHY(exp1, mu_f, adapt_st%sigma)
                end do

                if (f .GT. adapt_st%F_MAX) f = adapt_st%F_MAX

        END SUBROUTINE calc_CR_F


        ! Insertion of candidate

        SUBROUTINE combine_shade(exp1,opts1,common_vars,pop, new_comb, adapt_st, xl, xu, state)
        ! Explicit, not inherited through scattersearchfunctions: the build does
        ! not recompile that module when common_functions changes, so a newly
        ! added procedure would not reach here through the transitive USE.
        ! ONLY, and the list is what this routine actually calls: an unqualified
        ! USE re-exports every public name of common_functions into a routine
        ! that wants three of them, and hides which three.
        USE common_functions, ONLY: draw_donors, rand_index, RETURN_RANDOM_NUMBER
        IMPLICIT NONE
        TYPE(C_PTR), INTENT(INOUT) :: exp1
        TYPE(opts),INTENT(IN) :: opts1
        TYPE(adapt_shade), INTENT(INOUT) :: adapt_st
        TYPE(algorithm_common_vars), INTENT(INOUT) :: common_vars
        TYPE(populations), INTENT(INOUT) :: pop
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:,:),ALLOCATABLE, INTENT(INOUT) :: new_comb
        ! The problem's box (problem1%XL/XU), only read: assumed shape and
        ! INTENT(IN), so any array of bounds will do and none can be written.
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), INTENT(IN) :: xl, xu
        INTEGER :: state
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: temp_sol
        INTEGER :: random_variable

        !  LOCAL VARS
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: cr, f, randomCR

        INTEGER :: i, j, point1, point2, pbest_selected
        ! THE MUTATION HAPPENS IN NATURAL COORDINATES. The
        ! population and the archive are the problem's own points, the child is built
        ! from them and bounded with the problem's own box (xl/xu = problem1%XL/XU); the
        ! log scale is used only where new points are drawn. fede6a7 had moved the
        ! mutation into the log box because the bound rule was applied with LOG bounds to
        ! a NORMAL child, which contracted the population; what that commit fixed --
        ! a point and its bounds in the same space -- natural coordinates give without
        ! converting anything. A deliberate difference from MATLAB's eLSHADE+, which
        ! changes the variables of the whole problem (eLSHADEplus_interface.m:219-247).
        ! WITH <log_search> 1 these same lines mutate in the
        ! sampling space: the population and the archive are its points and xl/xu
        ! its box (chargebounds hands problem1%XL/XU the sampling box), so a point
        ! and its bounds are still in one space -- the log one, chosen at setup.
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:,:), ALLOCATABLE :: xpop, xarc

        ! nvar rows, NOT common_vars%nrand. The loop below writes rows 1..nvar,
        ! and nrand is nvar only while <combination> is 1: with combination 2 it
        ! is 1 and every child but the first coordinate was written past the end
        ! of the array. The kernel forces combination = 1 at entry, so
        ! the two agree today; sizing the array by what is written to it is what
        ! makes that a belt and not the only brace.
        ALLOCATE( new_comb(common_vars%nvar,opts1%globaloptions%dim_refset))

        ALLOCATE(xpop(common_vars%nvar, opts1%globaloptions%dim_refset))
        xpop = pop%refset%x(:, 1:opts1%globaloptions%dim_refset)
        ALLOCATE(xarc(common_vars%nvar, MAX(adapt_st%current_size_archive, 1)))
        xarc = 0.0d0
        if (adapt_st%current_size_archive .GT. 0) xarc = adapt_st%archive(:, 1:adapt_st%current_size_archive)
        DO i=1,opts1%globaloptions%dim_refset
                CALL calc_CR_F(exp1, opts1, adapt_st, cr, f)
                ! pbest: one of the pbest_size best, AT RANDOM and without
                ! excluding i. The refset is sorted at the start of every
                ! iteration of the main loop (line 174), so the first pbest_size
                ! ARE the best and a direct index is enough.
                ! MATLAB (eLSHADEplus.m:611-613):
                !     randindex = ceil(rand*pNP);  randindex = max(1,randindex);
                !     pbest = Refset(sorted_index(randindex),:)
                ! It does not exclude i: if pbest == i comes up, the
                ! f*(pbest - x_i) term vanishes and the mutation degenerates to
                ! x_i + f*(x_p1 - x_p2), which is a legitimate case. Excluding it
                ! biased the choice, and the bias grows as LPSR shrinks the
                ! population (down to 4 individuals).
                pbest_selected = rand_index(RETURN_RANDOM_NUMBER(exp1), adapt_st%pbest_size)

                ! THE GUARANTEED CROSSOVER DIMENSION IS DRAWN OVER nvar, NOT
                ! OVER dim_refset. The code compared `j == random_variable` with j
                ! running 1..nvar while random_variable was drawn from
                ! 1..dim_refset. On the real B2 run that is nvar=116 against
                ! dim_refset=2088: 94% of the time it fell outside [1,nvar] and
                ! there was NO guaranteed dimension, so a low CR could leave the
                ! child IDENTICAL to the parent and waste the evaluation -- which
                ! is precisely what j_rand exists to prevent. coshade.f90 already
                ! did it right. MATLAB: cols = floor(rand*nvar)+1.
                random_variable = rand_index(RETURN_RANDOM_NUMBER(exp1), common_vars%nvar)

                ! p1 != i, and p2 not in {i, p1} over population + archive.
                ! MATLAB requires only rep = (p1==p0) and
                ! rep = ((p2 == p1) | (p2 == p0)); NEITHER excludes pbest.
                ! The draw lives in common_functions so coshade runs the very
                ! same code -- it had kept the pre-fix exclusions.
                CALL draw_donors(exp1, i, opts1%globaloptions%dim_refset, &
                                 adapt_st%current_size_archive, point1, point2)

                ! point1 == point2 == i is draw_donors saying the population is
                ! too small for a legal draw (see its header). No legal draw can
                ! produce it. The child is then its parent for this generation --
                ! which is what the mutation degenerates to anyway once there is
                ! nothing to mutate with.
                if ((point1 .EQ. i) .AND. (point2 .EQ. i)) then
                    new_comb(:,i) = pop%refset%x(:,i)
                    adapt_st%cr_list(i) = cr
                    adapt_st%f_list(i) = f
                    CYCLE
                end if

                DO j=1,common_vars%nvar
                    randomCR = RETURN_RANDOM_NUMBER(exp1)
                    if ((randomCR .LE. cr) .OR. (j ==random_variable)) then
                        if (point2 .GT. opts1%globaloptions%dim_refset) then
                            temp_sol = xarc(j,point2-opts1%globaloptions%dim_refset)
                        else
                            temp_sol = xpop(j,point2)
                        end if

                        new_comb(j,i) = xpop(j,i) + &
                              f * (xpop(j,pbest_selected) - xpop(j,i)) + &
                              f * (xpop(j,point1) - temp_sol)
                    else
                      new_comb(j,i) = xpop(j,i)
                    end if

                END DO


                CALL SHADEbounds(new_comb(:,i), xpop(:,i), common_vars%nvar, xl, xu)

                adapt_st%cr_list(i) = cr
                adapt_st%f_list(i) = f

            END DO
            DEALLOCATE(xpop, xarc)

END SUBROUTINE combine_shade
        
        

        SUBROUTINE uptade_adaptive_scheme(exp1, adapt_st)
        IMPLICIT NONE
        TYPE(adapt_shade), INTENT(INOUT) :: adapt_st
        TYPE(C_PTR), INTENT(INOUT) :: exp1
        INTEGER :: i, n
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: temp_sum_sf, temp_sum_cr, sum1, weight
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: mcr_previo

!        print *, "uptade_adaptive_scheme"
        IF (ALLOCATED(adapt_st%weight_vector)) THEN
            temp_sum_sf = 0d0;
            temp_sum_cr = 0d0;
            sum1 = 0d0
            
            
            adapt_st%pos_memory = adapt_st%pos_memory + 1
            if (adapt_st%pos_memory > adapt_st%size_memory_adapt) adapt_st%pos_memory = 1
            
            ! MCR's terminal value (-1) is STICKY in LSHADE (Tanabe &
            ! Fukunaga 2014) and in the eLSHADE+ reference from MEIGO2: once a
            ! memory entry is marked, it stays marked and keeps yielding CR = 0
            ! forever. The value has to be saved BEFORE clearing the slot,
            ! because just below it is reused as an accumulator.
            !
            ! The old code tested `memory_cr(pos_memory) .LE. -1d0` AFTER setting
            ! it to 0d0 and adding weighted squares to it: always >= 0, i.e. an
            ! UNREACHABLE condition and dead code. The entry came back to life on
            ! the next update. Verified against MATLAB in validation/elshade
            ! (case 'terminal_persiste': the reference gives -1 while this gave
            ! 0.85294117647058820).
            mcr_previo = adapt_st%memory_cr(adapt_st%pos_memory)
            adapt_st%memory_f(adapt_st%pos_memory) = 0d0
            adapt_st%memory_cr(adapt_st%pos_memory) = 0d0
            
            n = size(adapt_st%weight_vector)
            DO i = 1,  n
                sum1 = sum1 + adapt_st%weight_vector(i);
            END DO
        
            DO i = 1, n
                weight = adapt_st%weight_vector(i) / sum1;
        
                adapt_st%memory_f(adapt_st%pos_memory)  = adapt_st%memory_f(adapt_st%pos_memory)  &
                                                    + weight * adapt_st%success_f(i) * adapt_st%success_f(i)
                temp_sum_sf = temp_sum_sf + weight * adapt_st%success_f(i)
                
                adapt_st%memory_cr(adapt_st%pos_memory) = adapt_st%memory_cr(adapt_st%pos_memory) &
                                                    + weight * adapt_st%success_cr(i) * adapt_st%success_cr(i)
                temp_sum_cr = temp_sum_cr + weight * adapt_st%success_cr(i)
            END DO
            
            !adapt_st%memory_f(adapt_st%pos_memory)  = adapt_st%memory_f(adapt_st%pos_memory)  / temp_sum_sf
			IF (temp_sum_sf > 0d0) THEN
				adapt_st%memory_f(adapt_st%pos_memory) = adapt_st%memory_f(adapt_st%pos_memory) / temp_sum_sf
			ELSE
				adapt_st%memory_f(adapt_st%pos_memory) = 0.5d0
			END IF
            
            IF ((temp_sum_cr .EQ. 0d0) .OR. (mcr_previo .LE. -1d0)) THEN
                adapt_st%memory_cr(adapt_st%pos_memory) = -1d0
            ELSE
                adapt_st%memory_cr(adapt_st%pos_memory) = adapt_st%memory_cr(adapt_st%pos_memory) / temp_sum_cr
            END IF

            CALL reset_success_lists(adapt_st)
            
!            print *, adapt_st%memory_f
!            print *, adapt_st%memory_cr
            
        END IF
            
        END SUBROUTINE uptade_adaptive_scheme


! ----------------------------------------------------------------------
! SUBROUTINES apply_update_solution_adapt
! ----------------------------------------------------------------------   
    SUBROUTINE apply_update_solution_adapt( exp1, members_to_update, refset, candidateset, adapt_st, nvar )
        IMPLICIT NONE
        TYPE(Refsettype), INTENT(INOUT) :: refset, candidateset
        TYPE(C_PTR), INTENT(INOUT) :: exp1
        INTEGER, DIMENSION(:), ALLOCATABLE, INTENT(INOUT)  ::  members_to_update
        TYPE(adapt_shade), INTENT(INOUT) :: adapt_st
		INTEGER, INTENT(INOUT) :: nvar
        INTEGER :: i
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: value1, weight_aux
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE :: element

        if (ALLOCATED(members_to_update)) then
        
                do i = 1, size(members_to_update)
                    value1 = refset%fpen(members_to_update(i))
                    
                    if (value1 .GT. candidateset%fpen(members_to_update(i))) THEN
                        
                        element = refset%x(:,members_to_update(i)) 
                        CALL add_archive(adapt_st, exp1, element, nvar)
                        
                    end if
                    
                    ! `value1 .EQ. NAN` NEVER detects a NaN: under IEEE every comparison
                    
                    ! against NaN is false, including equality with itself. So a NaN
                    
                    ! fitness fell straight through this guard and the difference below
                    
                    ! put a NaN into weight_vector, which then poisons the weighted
                    
                    ! Lehmer mean that adapts MCR and MF -- from that point on the
                    
                    ! adaptation means nothing, silently. Same defect that was fixed in
                    
                    ! dhc.f90; the test that works is `x .NE. x`.
                    
                    ! The weight is checked too: candidateset%fpen can be the non-finite
                    
                    ! one even when value1 is perfectly good.
                    
                    weight_aux = ABS(value1 - candidateset%fpen(members_to_update(i)))
                    
                    if (evaluation_failed(value1) .OR. evaluation_failed(weight_aux)) THEN
                        CALL dynamicArray_add_element(adapt_st%weight_vector, 1d-9)
                                                                        
                    else 
                    
                        CALL dynamicArray_add_element(adapt_st%weight_vector, weight_aux)
                                                                        
                                                                        
                    end if
                    CALL dynamicArray_add_element(adapt_st%success_cr, adapt_st%cr_list(members_to_update(i)))
                    CALL dynamicArray_add_element(adapt_st%success_f,  adapt_st%f_list(members_to_update(i)))
                end do
        end if
        
        ! print *, "apply_update_solution_adapt end"
    END SUBROUTINE apply_update_solution_adapt
    
    
    
    SUBROUTINE dynamicArray_add_element(dynamicArray, element)
        IMPLICIT NONE
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: dynamicArray
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), INTENT(IN) :: element
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE :: temp_dynamicArray
        integer :: n

        if (allocated(dynamicArray)) then
            n = size(dynamicArray)
            allocate(temp_dynamicArray(n + 1))
            temp_dynamicArray(1:n) = dynamicArray
            temp_dynamicArray(n + 1) = element
            deallocate(dynamicArray)
            allocate(dynamicArray(n + 1))
            dynamicArray = temp_dynamicArray
            deallocate(temp_dynamicArray)
        else
            allocate(dynamicArray(1))
            dynamicArray(1) = element
        end if
    END SUBROUTINE dynamicArray_add_element
    
            
            
    SUBROUTINE dynamicArray2_add_element(dynamicArray2, element, nvar, n)
        IMPLICIT NONE
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:,:), ALLOCATABLE, INTENT(INOUT) :: dynamicArray2
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE, INTENT(IN) :: element
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:,:), ALLOCATABLE :: temp_dynamicArray2
        integer, INTENT(IN) :: n, nvar

        if (allocated(dynamicArray2)) then

            allocate(temp_dynamicArray2(nvar, n + 1))
            temp_dynamicArray2(:,1:n) = dynamicArray2(:, 1:n)
            temp_dynamicArray2(:,n + 1) = element
            deallocate(dynamicArray2)
            allocate(dynamicArray2(nvar, n + 1))
            dynamicArray2 = temp_dynamicArray2
            deallocate(temp_dynamicArray2)
        else
            allocate(dynamicArray2(size(element), 1))
            dynamicArray2(:,1) = element
        end if
    END SUBROUTINE dynamicArray2_add_element
    
    
    ! The external archive of replaced parents (eLSHADEplus.m:649-658).
    !
    ! current_size_archive is the single truth about how many individuals the
    ! archive holds: it is equal to SIZE(archive,2) after every operation here.
    ! It was not. The first insertion took the `else` branch, which allocates
    ! one column and leaves the counter at 0, and every later insertion
    ! incremented the counter BEFORE appending, so the array always carried one
    ! column more than the counter admitted. That last column was dead weight:
    ! draw_donors draws donors over dim_refset + current_size_archive and the
    ! replacement branch below draws over the bound, so nothing could ever
    ! select it -- and the archive grew one slot past its own bound.
    !
    ! `n` is gone from the argument list on purpose. Every caller passed
    ! adapt_st%current_size_archive itself, so the dummy aliased a component
    ! this routine assigns to, which the standard does not allow and which made
    ! the insertion depend on the compiler passing it by reference.
    !
    ! MATLAB keeps the archive duplicate-free (`unique(archive,'rows')`), so an
    ! individual already in it is not inserted again: without that, a parent
    ! replaced over several generations occupies several slots at once and the
    ! donor draw is biased towards it.
    SUBROUTINE add_archive(adapt_st, exp1, element, nvar)
        IMPLICIT NONE
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE, INTENT(IN) :: element
        TYPE(adapt_shade), INTENT(INOUT) :: adapt_st
        TYPE(C_PTR), INTENT(INOUT) :: exp1
        INTEGER, INTENT(IN) :: nvar
        INTEGER :: point1, j, ncols

        if (adapt_st%size_archive .LT. 1) RETURN

        ! No archive, no entries: restore the invariant before relying on it.
        if (.NOT. ALLOCATED(adapt_st%archive)) adapt_st%current_size_archive = 0

        if (ALLOCATED(adapt_st%archive)) then
            ! The first coordinate first, and only then the whole column: this
            ! runs once per replaced parent over an archive of ceil(1.4*NP)
            ! columns, so the full nvar-long compare has to be the exception.
            ! Two nested IFs, not .AND.: Fortran does not short-circuit.
            do j = 1, adapt_st%current_size_archive
                if (adapt_st%archive(1,j) .EQ. element(1)) then
                    if (ALL(adapt_st%archive(:,j) .EQ. element)) RETURN
                end if
            end do
        end if

        if (adapt_st%current_size_archive .LT. adapt_st%size_archive) then
            ncols = adapt_st%current_size_archive
            CALL dynamicArray2_add_element(adapt_st%archive, element, nvar, ncols)
            adapt_st%current_size_archive = ncols + 1
        else
            ! Full: one slot, drawn uniformly over the live columns, takes it.
            point1 = rand_index(RETURN_RANDOM_NUMBER(exp1), adapt_st%current_size_archive)
            adapt_st%archive(:,point1) = element
        end if

    END SUBROUTINE add_archive


    ! LPSR shrank the population, so the archive bound shrank with it
    ! (eLSHADEplus.m:508 recomputes ceil(1.4*NP) at every reduction and
    ! :654-657 drops the surplus). The kernel clamped the counter only, which
    ! left the surplus columns allocated and unreachable and broke the
    ! invariant current_size_archive == SIZE(archive,2).
    !
    ! ONE DELIBERATE DIVERGENCE: MATLAB keeps a RANDOM subset of the surviving
    ! rows, this keeps the lowest-numbered columns -- which are the oldest only
    ! until the archive first fills, because from then on add_archive overwrites
    ! a column drawn at random and a low index says nothing about age. Nothing
    ! the algorithm reads orders the archive, so no criterion is lost; and a
    ! deterministic trim keeps this routine out of the RNG stream.
    SUBROUTINE trim_archive(adapt_st)
        IMPLICIT NONE
        TYPE(adapt_shade), INTENT(INOUT) :: adapt_st
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:,:), ALLOCATABLE :: temp_archive
        INTEGER :: keep

        if (.NOT. ALLOCATED(adapt_st%archive)) then
            adapt_st%current_size_archive = 0
            RETURN
        end if

        keep = MIN(adapt_st%current_size_archive, adapt_st%size_archive)
        keep = MIN(keep, SIZE(adapt_st%archive,2))

        if (keep .LT. 1) then
            DEALLOCATE(adapt_st%archive)
            adapt_st%current_size_archive = 0
            RETURN
        end if

        if (keep .LT. SIZE(adapt_st%archive,2)) then
            ALLOCATE(temp_archive(SIZE(adapt_st%archive,1), keep))
            temp_archive = adapt_st%archive(:,1:keep)
            DEALLOCATE(adapt_st%archive)
            ALLOCATE(adapt_st%archive(SIZE(temp_archive,1), keep))
            adapt_st%archive = temp_archive
            DEALLOCATE(temp_archive)
        end if

        adapt_st%current_size_archive = keep

    END SUBROUTINE trim_archive


    ! The success history of ONE generation. uptade_adaptive_scheme consumes it
    ! and it has to be empty again before the next generation appends to it, or
    ! the weighted Lehmer means that adapt MF and MCR average this generation's
    ! successes together with entries that are not successes at all.
    SUBROUTINE reset_success_lists(adapt_st)
        IMPLICIT NONE
        TYPE(adapt_shade), INTENT(INOUT) :: adapt_st

        if (ALLOCATED(adapt_st%weight_vector)) DEALLOCATE(adapt_st%weight_vector)
        if (ALLOCATED(adapt_st%success_cr))    DEALLOCATE(adapt_st%success_cr)
        if (ALLOCATED(adapt_st%success_f))     DEALLOCATE(adapt_st%success_f)
        adapt_st%pos_success = 0

    END SUBROUTINE reset_success_lists
    
    
    SUBROUTINE decrease_population(exp1, adapt_st, pop, common_vars, opts1, cputime1)
        USE common_functions, ONLY: shade_derived_sizes, shade_next_population_size, SHADE_MIN_POPULATION
        IMPLICIT NONE
        TYPE(C_PTR), INTENT(INOUT) :: exp1
        TYPE(opts), INTENT(INOUT) :: opts1
        TYPE(adapt_shade), INTENT(INOUT) :: adapt_st
        TYPE(algorithm_common_vars), INTENT(INOUT) :: common_vars
        TYPE(Refsettype) :: refset_new
        INTEGER :: size_new, end1
        INTEGER :: memory_size, pbest_size, archive_size
        INTEGER, DIMENSION(:), ALLOCATABLE :: refset_change_aux
        TYPE(populations), INTENT(INOUT) :: pop
        INTEGER, DIMENSION(:), ALLOCATABLE :: indvect
        REAL(C_DOUBLE), INTENT(INOUT) :: cputime1
        ! No memory_cr_aux / memory_f_aux: H does not follow the population, so
        ! the two memory arrays are not resized here and there is nothing to
        ! copy through.
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE :: cr_list_aux
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE :: f_list_aux
				
        ! LPSR: the size the budget consumed so far calls for, taking whichever
        ! budget binds -- the wall clock or the evaluation count. The time-only
        ! formula never shrank anything on an evaluation-bound run, where
        ! problem_specifications leaves maxtime at the 1e12 sentinel.
        size_new = shade_next_population_size(adapt_st%max_population, SHADE_MIN_POPULATION, &
                                              cputime1, opts1%useroptions%maxtime, &
                                              common_vars%nfuneval, opts1%useroptions%maxeval)
        
        if (opts1%globaloptions%dim_refset .GT. size_new) then
            if (opts1%useroptions%iterprint .eq. 1) then
                WRITE(*, '(A,I0,A,I0)') ' LPSR: population reduced from ', &
                                        opts1%globaloptions%dim_refset, ' to ', size_new
            end if
   
            CALL sort_refset(pop%refset, opts1, indvect)
            pop%refset_change = pop%refset_change(indvect)
			
            end1 = size_new    
            ALLOCATE(refset_change_aux(end1))
            refset_change_aux(1:end1) = 0
     
            CALL create_refset_empty( refset_new, common_vars%nvar, opts1, &
                                    common_vars%nconst, end1 )
            refset_new%x(:,1:end1) = pop%refset%x(:,1:end1)
            refset_new%f(1:end1) = pop%refset%f(1:end1)
            refset_new%fpen(1:end1) = pop%refset%fpen(1:end1)
            refset_new%penalty(1:end1) = pop%refset%penalty(1:end1)
            if (common_vars%nconst .GT. 0) then
                refset_new%nlc(:,1:end1) = pop%refset%nlc(:,1:end1)
            end if
            refset_new%cooperative(1:end1) = pop%refset%cooperative(1:end1)
            refset_change_aux(1:end1) = pop%refset_change(1:end1)

            CALL destroy_refsettype(pop%refset)
            CALL create_refset_empty( pop%refset, common_vars%nvar, opts1, common_vars%nconst, end1 )
            pop%refset%x = refset_new%x
            pop%refset%f = refset_new%f
            pop%refset%fpen = refset_new%fpen
            pop%refset%penalty = refset_new%penalty
            if (common_vars%nconst .GT. 0) then
                    pop%refset%nlc = refset_new%nlc
            end if
            pop%refset%cooperative = refset_new%cooperative 

            IF (ALLOCATED(pop%refset_change)) THEN
                        DEALLOCATE(pop%refset_change)
            ENDIF
            ALLOCATE(pop%refset_change(end1)) 
            pop%refset_change = refset_change_aux

            CALL destroy_refsettype(refset_new)
             
            if (ALLOCATED(refset_change_aux)) THEN 
                DEALLOCATE(refset_change_aux)
            endif
            
            opts1%globaloptions%dim_refset = end1    
			! The population shrank: p-best and the archive bound follow it, H does
			! not. H is 5 whatever NP is, and the two memory arrays are never
			! resized here, so memory_size is read and dropped on purpose.
			CALL shade_derived_sizes(end1, memory_size, pbest_size, archive_size)
			adapt_st%pbest_size  = pbest_size

			adapt_st%size_archive = archive_size
			! The surplus columns go with the bound, not just the counter.
			CALL trim_archive(adapt_st)

			ALLOCATE(cr_list_aux(end1))
			ALLOCATE(f_list_aux(end1))   
			cr_list_aux(1:end1) = adapt_st%cr_list(1:end1)
			f_list_aux(1:end1)  = adapt_st%f_list(1:end1)

			DEALLOCATE(adapt_st%cr_list)
			DEALLOCATE(adapt_st%f_list)

			ALLOCATE(adapt_st%cr_list(end1))
			ALLOCATE(adapt_st%f_list(end1))
			adapt_st%cr_list = cr_list_aux
			adapt_st%f_list = f_list_aux

			DEALLOCATE(cr_list_aux)
			DEALLOCATE(f_list_aux)
            
        end if
    
        
    END SUBROUTINE decrease_population
    


    
END MODULE modshade
