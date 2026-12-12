MODULE scattersearchtypes
    USE iso_c_binding
#ifdef MPI
        USE MPI
#endif

    INTEGER, PARAMETER :: PRECISION_D = 15
    INTEGER, PARAMETER :: RANGE_D = 307
   
    INTEGER, PARAMETER :: PRECISION_F = 7
    INTEGER, PARAMETER :: RANGE_F = 150  
    
    REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), PARAMETER :: TOL_PREC = &
            REAL(1d-18,KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))  
    
    REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), PARAMETER :: eps_m = &
            REAL(1d-18,KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))  
            
    REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), PARAMETER :: AUXPRECISIN = &
            REAL(10000d0,KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))  
       
    TYPE :: adapt_vars
        INTEGER :: gsolver
        INTEGER :: lsolver
        INTEGER :: size_dim_ess
        INTEGER :: size_dim_de
        INTEGER :: ncounter_pen
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: balance_pen
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: de_f
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: de_cr
        INTEGER :: mt_str
        INTEGER :: pending
    END TYPE
            
    TYPE :: local_solver_help_vars
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:,:), ALLOCATABLE :: local_solutions
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:,:), ALLOCATABLE :: initial_points
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE :: local_solutions_values
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE :: initial_points_values
        INTEGER :: evals_per_iter
        INTEGER :: n_minimum
        INTEGER :: n_critical
        INTEGER :: stage_1
        INTEGER :: stage_2
        INTEGER :: use_bestx
        INTEGER, DIMENSION(:), ALLOCATABLE  :: N_UPPER
        INTEGER, DIMENSION(:), ALLOCATABLE  :: N_LOWER
        TYPE(C_FUNPTR) ::  fobj_mysqp
        INTEGER :: pass_misqp
        ! Adaptive local-solver roulette, the "+" of eLSHADE+
        ! (eLSHADEplus.m:513-514, 796-832). w1 is the share of the uniform draw
        ! that goes to the first local solver, w2 the share that goes to the
        ! second, and 1-(w1+w2) the share that skips the local search; after
        ! each local call the arm that ran is re-weighted by how much it
        ! improved the best cost. They live here, not in the kernel, because
        ! they are the state of the adaptation: a weight recomputed from
        ! scratch every trigger -- which is what the 1/3 constants amounted to
        ! -- adapts to nothing. fbest_before holds the cost the running local
        ! search has to beat, recorded just before it is called.
        ! Only the shade roulette reads them: a run whose <solver> is
        ! configured has no roulette to weight, and coshade has no local-search
        ! call site at all yet.
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: w1
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: w2
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: fbest_before
    END TYPE local_solver_help_vars
    
    
    TYPE :: ess_common_vars
        INTEGER, DIMENSION(:), ALLOCATABLE :: index1
        INTEGER, DIMENSION(:), ALLOCATABLE :: index2
        INTEGER, DIMENSION(:), ALLOCATABLE :: index
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: MaxSubSet
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: MaxSubSet2
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:,:),ALLOCATABLE :: hyper_x_U
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:,:),ALLOCATABLE :: hyper_x_L
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:),ALLOCATABLE   :: ppp     
    END TYPE ess_common_vars
                
    TYPE :: algorithm_common_vars
        INTEGER :: NPROC
        INTEGER :: idp
        INTEGER :: parallel
        INTEGER :: cooperative
        INTEGER :: inititer
        INTEGER :: init_comm
        INTEGER :: sizeser ! SIZE OF SERIALIZATION DATA
        INTEGER :: iter
        INTEGER :: status
        INTEGER :: nvar
        INTEGER(C_LONG) :: nfuneval
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: last_send
        INTEGER(C_LONG) :: lastevals
        INTEGER :: index_cooperative
        INTEGER :: ncounter_slave_recv_sol
        INTEGER :: ncounter_slave_send_sol
        INTEGER :: pending_adaptation
        INTEGER :: out_solver
        INTEGER :: nrand
        INTEGER :: nconst
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:,:),ALLOCATABLE :: BKS_x
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:),ALLOCATABLE :: BKS_f
        INTEGER :: stopOptimization
        INTEGER :: fin
        INTEGER :: nreset
    END TYPE algorithm_common_vars    
        
    TYPE :: time_ess
        REAL(C_DOUBLE) :: timeparallel 
        REAL(C_DOUBLE) :: localsolvertime
        REAL(C_DOUBLE) :: starttime
        INTEGER :: clock_rate
        INTEGER :: clock_start
        INTEGER :: clock_stop
    END TYPE time_ess
            
    TYPE :: master_migration
        INTEGER(C_INT), DIMENSION(:), ALLOCATABLE :: vector_proc
        INTEGER, DIMENSION(:), ALLOCATABLE :: ocurrences_send
    END TYPE master_migration
    
    TYPE :: problem
        INTEGER :: empty 
        CHARACTER(len = 20) :: f
        INTEGER :: neq
        INTEGER :: int_var
        INTEGER :: bin_var
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE  :: vtr
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE :: XL
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE :: XU
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE :: CL
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE :: CU
        INTEGER :: ineq
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:,:), ALLOCATABLE :: X0
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE :: F0
    END TYPE problem

    TYPE :: uoptions
        INTEGER :: empty 
        INTEGER :: iterprint
        INTEGER :: plot
        INTEGER :: weight
        INTEGER :: nstuck_solution
        INTEGER :: strategy
        INTEGER :: inter_save        
        INTEGER(C_LONG_LONG) :: maxeval
        REAL(C_DOUBLE) :: maxtime
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: tolc
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: prob_bound
        INTEGER :: init_point
    END TYPE uoptions

    TYPE :: goptions
        INTEGER :: empty 
        INTEGER :: dim_refset ! -1 si es auto
        INTEGER :: ndiverse ! -1 si es auto
        INTEGER :: initiate
        INTEGER :: combination
        INTEGER :: regenerate
        INTEGER :: intens
        INTEGER :: diverse_criteria
        INTEGER :: n_stuck
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: tolf
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: tolx
        CHARACTER(len = 20,kind=C_CHAR) :: delete
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: f_de
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: cr_de   
        CHARACTER(len = 20,kind=C_CHAR) :: mutation_de   
	CHARACTER(len = 3, kind=C_CHAR) :: global_solver
    END TYPE goptions

    TYPE :: extraparametters
        INTEGER :: empty
        INTEGER(KIND=8), DIMENSION(:), ALLOCATABLE :: texp ! nf2kb parametter
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:,:), ALLOCATABLE :: yexp ! nf2kb parametter
        REAL(C_FLOAT) :: k1 ! solnp parametter
        REAL(C_FLOAT) :: k2 ! solnp parametter
        REAL(C_FLOAT) :: k3 ! solnp parametter
        REAL(C_FLOAT) :: k4 ! solnp parametter
    END TYPE extraparametters

    TYPE :: loptions
        INTEGER :: empty 
        INTEGER :: tol
        INTEGER :: iterprint
        INTEGER :: n1
        INTEGER :: n2
        INTEGER :: bestx
        INTEGER :: merit_filter
        INTEGER :: distance_filter
        INTEGER :: wait_maxdist_limit
        INTEGER :: wait_th_limit
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: threshold_local
        REAL(C_DOUBLE) :: thfactor
        REAL(C_DOUBLE) :: maxdistfactor
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: balance
        TYPE(extraparametters) :: extrap        
        CHARACTER(len = 20,kind=C_CHAR) :: solver
        ! <local_solvers>, canonical "a,b", C-terminated: the roulette pair.
        CHARACTER(len = 64,kind=C_CHAR) :: local_solvers
        CHARACTER(len = 20,kind=C_CHAR), DIMENSION(:), ALLOCATABLE :: finish
		TYPE(local_solver_help_vars) :: local_solver_var
    END TYPE loptions

    TYPE :: opts
        INTEGER :: empty
        TYPE(uoptions) :: useroptions
        TYPE(goptions) :: globaloptions
        TYPE(loptions) :: localoptions
    END TYPE opts

    TYPE :: Refsettype
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:,:), ALLOCATABLE :: x
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE :: f
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE :: fpen
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:,:), ALLOCATABLE :: nlc
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE :: penalty
        INTEGER, DIMENSION(:), ALLOCATABLE :: parent_index
        INTEGER, DIMENSION(:), ALLOCATABLE :: cooperative
    END TYPE Refsettype

    TYPE :: populations
        TYPE(Refsettype) :: solutionset
        TYPE(Refsettype) :: refset
        TYPE(Refsettype) :: candidateset
        TYPE(Refsettype) :: childset
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), &
                 DIMENSION(:,:),ALLOCATABLE :: solutions
        INTEGER, DIMENSION(:), ALLOCATABLE :: members_update
        INTEGER, DIMENSION(:), ALLOCATABLE :: candidate_update
        INTEGER, DIMENSION(:), ALLOCATABLE :: members_to_update
        INTEGER, DIMENSION(:), ALLOCATABLE :: refset_change
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), &
                 DIMENSION(:,:), ALLOCATABLE :: parents_index1
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), &
                 DIMENSION(:,:), ALLOCATABLE :: parents_index2
    END TYPE populations

    
    TYPE :: resultsf
        TYPE(Refsettype) :: refsett
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE :: fbest
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE :: xbest
        REAL(C_DOUBLE)  :: cputime
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE :: f
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:,:), ALLOCATABLE :: x
        REAL(C_DOUBLE), DIMENSION(:), ALLOCATABLE :: time
        INTEGER(C_LONG), DIMENSION(:), ALLOCATABLE :: neval
        INTEGER(C_LONG) :: numeval
        INTEGER(C_LONG_LONG) :: local_solutions
        INTEGER(C_LONG_LONG), DIMENSION(:), ALLOCATABLE :: local_solutions_values
        INTEGER(C_LONG_LONG) :: end_crit
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: totaliter 
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: timevtr
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: totalvtr
        REAL(C_DOUBLE) :: timetotal
    END TYPE resultsf
    
        

    TYPE :: outfuction
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: value
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: value_penalty
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: pena
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE :: nlc
        INTEGER :: include
        ! 1 when the run-time budget guard REFUSED this point instead of
        ! evaluating it. That is not the same thing as include = 0: a skipped
        ! point is kept out of the reference set like a failed one (nothing was
        ! computed, so there is no cost to put there), but it is not a failed
        ! evaluation and it is not an evaluation at all -- the callers do not
        ! count it in nfuneval and ssm_evalfc does not count it in
        ! EVALUATION FAILED. Default-initialised so that the few places that
        ! build an outfuction by hand, setting only %include, cannot leave it
        ! undefined.
        INTEGER :: skipped = 0
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE :: x
    END TYPE outfuction
    

    REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), PARAMETER :: INFINITE = 1.7976931348623158D308
    
    
    TYPE :: topology_data_fortran
        INTEGER :: num_r
        INTEGER :: num_left
        INTEGER, DIMENSION(:), ALLOCATABLE :: rigth
        INTEGER, DIMENSION(:), ALLOCATABLE :: left
    END TYPE
    
    TYPE :: adapt_shade
        INTEGER :: pos_success
        INTEGER :: pos_memory
        INTEGER :: size_memory_adapt
        INTEGER :: pbest_size
		INTEGER :: bool_archive
		INTEGER :: size_archive
		INTEGER :: current_size_archive
		! min_population and pbest_rate are gone: both were written once in
		! create_adapt_vars and never read again. The population floor is the
		! SHADE_MIN_POPULATION parameter of common_functions, which is what
		! shade_next_population_size and decrease_population actually use, and
		! the p-best rate lives inside shade_derived_sizes with the rest of the
		! sizes eLSHADE+ derives from NP.
		INTEGER :: max_population
		REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: sigma
		REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE :: weight_vector
		REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE :: success_cr
		REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE :: success_f
		REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE :: memory_cr
		REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE :: memory_f
		REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE :: cr_list
		REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE :: f_list
		REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: CR_MIN
		REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: CR_MAX
		REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: F_MIN
		REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: F_MAX
		REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:,:), ALLOCATABLE :: archive
	END TYPE

END MODULE scattersearchtypes
