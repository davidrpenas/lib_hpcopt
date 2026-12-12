MODULE parallelscattersearchfunctions
    USE iso_c_binding
    USE scattersearchtypes
    USE common_functions
    USE qsort_module
    USE scattersearchfunctions
    USE funcevalinterface
    USE localsolver
#ifdef OPENMP
    USE omp_lib
#endif
    
#ifdef MPI2
    
CONTAINS


! ----------------------------------------------------------------------
! SUBROUTINES asynchronous_master_acess
! ----------------------------------------------------------------------
SUBROUTINE asynchronous_master_acess (exp1,opts1,problem1,refset,fin,nfuneval,fbest,stopOptimization, sizeser, &
                                    nconst, nvar, starttime, vector_proc, ocurrences_send,common_vars)
    IMPLICIT NONE    
    TYPE(opts), INTENT(INOUT) :: opts1
    TYPE(C_PTR),  INTENT(INOUT) :: exp1
    TYPE(algorithm_common_vars) :: common_vars    
    TYPE(problem), INTENT(INOUT) :: problem1
    INTEGER, INTENT(INOUT) :: fin, stopOptimization
    INTEGER :: init
    INTEGER, DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: ocurrences_send
    INTEGER, ALLOCATABLE, DIMENSION(:), INTENT(INOUT) :: vector_proc

    INTEGER(C_LONG), INTENT(IN) :: nfuneval
    REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: fbest
    REAL(C_DOUBLE), INTENT(INOUT) :: starttime
    INTEGER, INTENT(IN) :: sizeser, nconst, nvar
    TYPE(Refsettype), INTENT(INOUT) :: refset
    INTEGER :: flag, cooperativempitestess, dest, NPROC, i,resultflag,send_solution_to_slaves, checkcandidate
    REAL(KIND = SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)):: VTR
    REAL(KIND = SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) ::cputime3,cputime4
    REAL(KIND = SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)),DIMENSION(:,:),ALLOCATABLE :: serializedata, &
                                                                               selectserializedata!, serializedatapending
    REAL(KIND = SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)),DIMENSION(:,:),ALLOCATABLE :: BKS_M_x
    REAL(KIND = SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)),DIMENSION(:),ALLOCATABLE :: BKS_M_f
    REAL(KIND = SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: last_send
    TYPE(Refsettype) :: newsol, candidatesol
    REAL(C_DOUBLE) :: calctimempi
    INTEGER :: idsender, first_communication
    REAL(KIND = SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: INF, lasttime, threshold_imp
    REAL(KIND = SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))  ::  percentage    
    INTEGER :: diffusions, lastdiffusions, lastdiffusionsset, nrejects
    REAL(KIND = SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)),DIMENSION(:),ALLOCATABLE :: slaveComm, slaveScore, slaveScore_aux
    INTEGER,DIMENSION(:),ALLOCATABLE :: orderindexscore, counter_adapt_request
    INTEGER :: resultflag_adapt, idslave_to_adapt, accept, MAX_ADAPT, MAX_ADAPT_DE, MAX_ADAPT_ESS
    INTEGER :: counter_adapt_de, counter_adapt_ess, counter_adapt, bestid, send_counter
    TYPE(adapt_vars), DIMENSION(:), ALLOCATABLE :: adapt_master, adapt_master_origin
    INTEGER, DIMENSION(:), ALLOCATABLE :: STATE
    INTEGER :: LASTSENDADAPT
    INTEGER :: counter_total_msg_recv  
    ! The fin code a latched run-time budget guard asks for.
    INTEGER :: fin_latched
    ! O4: the count the master records on its own convergence rows.
    ! INTEGER(C_LONG), because savehdf5point takes a C long -- a plain
    ! Fortran INTEGER here would be four bytes against eight.
    INTEGER(C_LONG) :: master_n_eval
 
    LASTSENDADAPT=-1 
    master_n_eval = -1_C_LONG
    init = 0
    CALL setNPROC(exp1, NPROC)
    CALL setdblmax(INF)
    last_send = INF
    ALLOCATE(STATE(NPROC-1))
    CALL init_adapt_vars(exp1,adapt_master, NPROC, common_vars%nvar, opts1, STATE)
    CALL init_adapt_vars(exp1,adapt_master_origin,NPROC, common_vars%nvar, opts1, STATE)
    ALLOCATE(slaveComm(NPROC-1))
    ALLOCATE(slaveScore(NPROC-1))
    ALLOCATE(counter_adapt_request(NPROC-1))
    slaveComm = 0d0
    slaveScore = 0d0
    counter_adapt_request = 0
    MAX_ADAPT = FLOOR(1d0 * REAL(NPROC-1,KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))/2d0)
    MAX_ADAPT_DE  = FLOOR(3d0*MAX_ADAPT/4d0)
    MAX_ADAPT_ESS = FLOOR(3d0*MAX_ADAPT/4d0)
    CALL setparallelsacessfieldsmaster(exp1, threshold_imp );

    nrejects = 0

    ALLOCATE(selectserializedata(sizeser,1))
    ALLOCATE(BKS_M_x(nvar,1))
    ALLOCATE(BKS_M_f(1))
    BKS_M_x=0
    BKS_M_f=INF
    lasttime=0d0
    first_communication = 1

    do while (fin < 1) 
        ! CHECK STOPPING CRITERIA
        cputime3 = calctimeMPI(exp1,starttime)
        if (fin < 1) THEN
            do i = 1, NPROC
                if (fin .NE. 3) then
                    dest = i - 1
                    if (dest .NE. 0) THEN
                        flag = cooperativempitestess(exp1, dest )
                        if (flag .EQ. 1) THEN
                            fin = 3
                        end if
                    end if
                end if
            end do
        end if
        ! THE GUARD DECIDES HERE TOO -- see budget_latched_stop
        ! (common_functions.f90). A latched run-time budget refuses every
        ! evaluation from then on, so nfuneval is frozen and NOTHING the
        ! test below watches can become true again: the cooperative solve
        ! spun forever. Set BEFORE the call on purpose -- the C side skips
        ! its own tests on a non-zero stop but still sends the tag-200 stop
        ! signal to the other ranks, so a latched rank ends the whole run
        ! exactly like a natural stop does.
        if (fin .LT. 1) then
            if (budget_latched_stop(fin_latched)) fin = fin_latched
        end if
        CALL asynchronousstoppingcriteriaess(exp1, fin, nfuneval,BKS_M_f,cputime3,&
                                                    opts1%useroptions%maxtime,stopOptimization)
        CALL create_refset_empty ( newsol, nvar, opts1, nconst, 1 )
        CALL create_refset_empty ( candidatesol, nvar, opts1, nconst, 1 )
        candidatesol%fpen=BKS_M_f
        candidatesol%x=BKS_M_x
        ALLOCATE(serializedata(sizeser,1))
        send_solution_to_slaves = 0
        checkcandidate = 0
        
! MASTER RECEIVED FROM SLAVES              
        if (fin < 1) THEN
            do i = 1, NPROC-1
                    resultflag = 1
                    CALL receivesolutionsmaster(exp1, i, serializedata,sizeser,resultflag)

                    if (resultflag .EQ. 1) then
                        counter_total_msg_recv = counter_total_msg_recv + 1 
                        CALL deserializerefset(newsol, nvar, 1, serializedata)
                        if (newsol%fpen(1) .NE. last_send) then
                                cputime3 = calctimeMPI(exp1,starttime)
                                CALL printrecvmasterlog(exp1, newsol%fpen(1),candidatesol%fpen(1),cputime3, i)
                        end if
                        if ( newsol%fpen(1) .LT. candidatesol%fpen(1) ) then
                            candidatesol = newsol
                            checkcandidate=1
                            idsender = i
                            selectserializedata = serializedata
                        end if
                    end if
            end do
        end if

        
! MASTER SEND TO SLAVES      
        if ((checkcandidate .EQ. 1)) then
            if (first_communication .EQ. 0) then
                cputime3 = calctimeMPI(exp1,starttime)        
                percentage = ( (( BKS_M_f(1) -  candidatesol%fpen(1) )  /  BKS_M_f(1) ) * 100d0 )
                CALL calc_percentage( BKS_M_f(1) ,  candidatesol%fpen(1) , percentage)

                if (candidatesol%fpen(1) .NE. last_send) then
                        CALL printcomparenewsolutionmasterlog( exp1, candidatesol%fpen(1), BKS_M_f(1), percentage , &
                                       cputime3,threshold_imp ) 
                        slaveComm(idsender) = slaveComm(idsender) + 1d0
                        slaveScore(idsender) = slaveComm(idsender)*calctimeMPI(exp1,starttime)
                end if
                
                if ( (percentage .ge. threshold_imp ) .OR. ( candidatesol%fpen(1) .LT. problem1%vtr(1) )) then     
                    send_solution_to_slaves = 1   
                else
                    if (candidatesol%fpen(1) .NE. last_send) then 
                                nrejects = nrejects + 1
                    end if
                end if
                last_send = candidatesol%fpen(1)
            else
                first_communication = 0
                send_solution_to_slaves = 1  
                percentage = 0.0
            end if
        end if
        
        
        if (send_solution_to_slaves .EQ. 1) then
                CALL printstatemaster( candidatesol%fpen(1),  cputime3 )
                diffusions = diffusions + 1
                cputime3 = calctimeMPI(exp1,starttime)
                CALL printgant(exp1,cputime3,1)  
                ocurrences_send(idsender+1) =  ocurrences_send(idsender+1) + 1
                lasttime = cputime3 
                CALL masterupdatesolutionslaves(exp1 , selectserializedata, sizeser,idsender, init)        

                cputime4 = calctimeMPI(exp1,starttime)
                cputime3 = cputime4 - cputime3
                CALL printputmasterendlog(exp1 , cputime3, cputime4, candidatesol%fpen(1), idsender)
                CALL printpercentage(exp1, cputime4, candidatesol%fpen(1), percentage )
                ! UPDATE 
                BKS_M_f=candidatesol%fpen
                BKS_M_x=candidatesol%x
                ! cputime4, NOT cputime3. Four lines up, cputime3 stops being a
                ! wall-clock reading and becomes a DURATION:
                !     cputime3 = cputime4 - cputime3
                ! which printputmasterendlog does want as its second argument --
                ! it reports how long masterupdatesolutionslaves took. Handing
                ! that same delta to savehdf5point stamped every master
                ! convergence point with the length of one migration instead of
                ! the moment it happened, so /worker_0/convergence/time came out
                ! as ~0.00025 s values in no particular order while the slaves
                ! recorded 3.9, 4.3, 5.1, 12.7 ... The percentage log right above
                ! already uses cputime4 for exactly this purpose.
                ! master_n_eval, NOT nfuneval. nfuneval is the MASTER's own
                ! evaluation counter, and the master evaluates nothing: it
                ! receives solutions, compares them and hands them on. That is
                ! true of every method that runs this loop, not of saCeSS
                ! alone -- asynchronous_master_acess is CALLed from sacess.f90,
                ! hyper.f90, coshade.f90 and sacde.f90, and rank 0 of all four
                ! gets its -1 rows from here.
                ! Its counter therefore sits at whatever the initialisation
                ! left it at and never moves, so /worker_0/convergence/n_eval
                ! and "convergence"."n_eval" of worker 0 were a flat column of
                ! a number that means nothing -- next to slave columns that
                ! really do count evaluations, and read by anything that plots
                ! fx against n_eval as though the two were comparable.
                ! -1 says "this rank made no evaluations of its own" in both
                ! formats: a signed 64-bit column cannot hold a null, an
                ! honest sentinel is cheaper than a reduction on every row,
                ! and no real count can collide with it. The run-wide total
                ! is in /global/n_eval and in "global"."n_eval", where it is
                ! reduced once. Documented in output_hdf5.h and output_json.h.
                CALL savehdf5point(exp1, candidatesol%fpen(1), candidatesol%x(:,1), nvar, master_n_eval, cputime4)
            
                cputime3 = calctimeMPI(exp1,starttime)
                CALL printgant(exp1,cputime3,3)  
        end if

        ! ADAPTATION THRESHOLD
        CALL adaptation_threshold2( threshold_imp, nrejects, NPROC )
        
        ! ADAPTATION SETTINGS
        resultflag_adapt = 0
        CALL adaptationcheck(exp1, resultflag_adapt, idslave_to_adapt)
        
        if ( resultflag_adapt .GT. 0 )  then 
            CALL adaptation_scores_master(exp1,adapt_master,adapt_master_origin,slaveScore,&
                              counter_adapt_request,starttime,resultflag_adapt,&
                              MAX_ADAPT,MAX_ADAPT_DE,MAX_ADAPT_ESS,idslave_to_adapt,NPROC,slaveComm,STATE,LASTSENDADAPT)
        end if 
    


        CALL destroy_refsettype(newsol)
        CALL destroy_refsettype(candidatesol)
        if (ALLOCATED(serializedata) ) DEALLOCATE(serializedata)
    
    end do

    if (ALLOCATED(adapt_master)) DEALLOCATE(adapt_master)
    if (ALLOCATED(adapt_master_origin)) DEALLOCATE(adapt_master_origin)

    DEALLOCATE(slaveComm)
    DEALLOCATE(slaveScore)    
    DEALLOCATE(counter_adapt_request)
    if (ALLOCATED(selectserializedata) ) DEALLOCATE(selectserializedata)
    DEALLOCATE(BKS_M_x)
    DEALLOCATE(BKS_M_f)
    DEALLOCATE(STATE)
END SUBROUTINE asynchronous_master_acess



SUBROUTINE adapt_slave(exp1,opts1,problem1,fitnessfunction,common_vars,nfuneval, xl_log,xu_log,hyper_x_L,hyper_x_U, &
            MaxSubSet,MaxSubSet2,ppp,index1, index2, index,nconst,refset,fbest,xbest,refset_change,local_solver_var,time, &
            ncounter_slave_recv_sol, ncounter_slave_send_sol, pending_adaptation, last_evals,bks_in_population_flag,typemet)
    IMPLICIT NONE
    TYPE(time_ess), INTENT(INOUT) :: time
    TYPE(local_solver_help_vars) :: local_solver_var    
    TYPE(C_PTR),  INTENT(INOUT) :: exp1
    TYPE(algorithm_common_vars), INTENT(INOUT) :: common_vars
    TYPE(opts), INTENT(INOUT) :: opts1 
    TYPE(problem), INTENT(INOUT) :: problem1
    TYPE(C_FUNPTR), INTENT(INOUT) :: fitnessfunction ! fobj
    INTEGER(C_LONG), INTENT(INOUT) :: last_evals, nfuneval
    INTEGER, INTENT(INOUT) :: pending_adaptation
    INTEGER, INTENT(INOUT) :: bks_in_population_flag
    REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:,:), ALLOCATABLE, INTENT(INOUT) :: hyper_x_L, hyper_x_U
    REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), INTENT(INOUT) :: MaxSubSet, MaxSubSet2
    REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: ppp
    INTEGER, DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: index1, index2, index      
    REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)),DIMENSION(:),ALLOCATABLE, INTENT(INOUT)  :: xl_log,xu_log
    INTEGER, INTENT(IN) :: nconst
    TYPE(Refsettype), INTENT(INOUT) :: refset
    REAL(KIND = SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE, INTENT(INOUT) ::  fbest, xbest
    INTEGER, DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: refset_change
    INTEGER, INTENT(INOUT) :: ncounter_slave_recv_sol, ncounter_slave_send_sol
    INTEGER :: adaptflag, ncounter, size_dim, accept
    ! 1 when adaptation_configuration actually reconfigured anything. It returns
    ! early, changing nothing, when there is no reference set to rebuild from.
    INTEGER :: adapted
    REAL(KIND = SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: balance
    REAL(KIND = SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: cputime3,  calctimeMPI
    INTEGER(C_LONG) :: threshold_adapt_evals
    INTEGER :: code,  mult_num_sendSol, minimum_num_sendSol
    REAL(KIND =C_DOUBLE) :: evals_threshold
    INTEGER :: gsolver, size_dim_de, mt_str
    REAL(KIND = SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: de_f, de_cr, cputime1
    INTEGER, INTENT(IN) :: typemet
    ! 1 while saCeSS's evaluation bound refuses every evaluation of this worker
    ! (ls_budget.c, budget_count_holding); 0 for every other method.
    INTEGER(C_INT) :: budgetcountholding

    CALL setparallelsacessfieldsslaves(exp1, evals_threshold, mult_num_sendSol, minimum_num_sendSol)

    threshold_adapt_evals = INT(REAL(common_vars%nvar)*evals_threshold,KIND=C_LONG)
 
    ! SEND OF ADAPTATION SIGNAL. Not while the evaluation bound holds this
    ! worker (spent, or blind until it hears from the others): the master's
    ! answer would rebuild the refset from evaluations the bound refuses, and a
    ! refused refill leaves copies of member 1 in it.
    if ((pending_adaptation .EQ. 0) .AND. (budgetcountholding() .EQ. 0)) then
            if ((ncounter_slave_recv_sol .GT. (( ncounter_slave_send_sol * mult_num_sendSol )+ minimum_num_sendSol)) .AND. &
                        ( bks_in_population_flag .NE. 1 )) then
                code = 1
                pending_adaptation = 1 
            end if

            if ( (nfuneval - last_evals) .GT. (threshold_adapt_evals) )  then
                code = 3
                pending_adaptation = 1 
            end if

            if (pending_adaptation .EQ. 1) then
                CALL sendslaveadaptsignal(exp1,code)
                cputime3 = calctimeMPI(exp1,time%starttime)
                CALL printadaptationslave(exp1, ncounter_slave_recv_sol, ncounter_slave_send_sol, (nfuneval - last_evals), cputime3)
            end if
    end if
    
    
    ! RECEPTION OF ADAPTATION DATA
    CALL checkadaptsettings(exp1, size_dim, ncounter, balance, adaptflag, accept, gsolver, size_dim_de, de_f, de_cr, mt_str)
    if (adaptflag .EQ. 1) then
       if (accept .EQ. 1 ) then
           last_evals = nfuneval
           ncounter_slave_recv_sol = 0
           ncounter_slave_send_sol = 0
           cputime1 = calctimeMPI(exp1,time%starttime)
           if (typemet .EQ. 0) CALL printganthyper(exp1,cputime1,3)
           if (( (gsolver .EQ. 1) .AND. (typemet .EQ. 0)) .OR. (typemet .EQ. 1)) then

              CALL adaptation_configuration( exp1,opts1,problem1,refset,common_vars, fbest,xbest, &
                    refset_change, local_solver_var, size_dim, balance, ncounter, &
                    index1, index2, index, MaxSubSet, MaxSubSet2, hyper_x_L, hyper_x_U, ppp, nconst, xl_log, xu_log, &
                    fitnessfunction, nfuneval, 1, adapted)

              ! ONLY IF THE ADAPTATION HAPPENED. adaptation_configuration returns
              ! without touching opts1 or the reference set when there is nothing
              ! to rebuild from (a slave whose budget guard has latched gets an
              ! empty reference set BY DESIGN). Switching the solver family after
              ! that left the process running eSS over a configuration that was
              ! never resized for it, and announced on the Gantt trace a switch
              ! that had not happened.
              if (adapted .EQ. 1) then
                if ((opts1%globaloptions%global_solver(1:2) .EQ. 'DE') .AND. (typemet .EQ. 0)) then
                  cputime1 = calctimeMPI(exp1,time%starttime)
                  CALL printganthyper(exp1,cputime1,2)
                end if

                ! ESS SLAVES
                opts1%globaloptions%global_solver='eSS'
                opts1%useroptions%nstuck_solution = 20
                CALL familyslave(exp1, 0)
              end if

            else if (((gsolver .EQ. 2) .AND. (typemet .EQ. 0)) .OR. (typemet .EQ. 2)) then

              ! The DE kernel needs DE_MIN_POPULATION members (see
              ! hete_param_DE2). init_adapt_vars floors size_dim_de at 5 for
              ! every method, saCeSS included, whose master logs it; the floor
              ! the DE kernel needs is applied here, where the size becomes a
              ! DE population, so that nothing changes for the others.
              if (size_dim_de .LT. DE_MIN_POPULATION) size_dim_de = DE_MIN_POPULATION

              CALL adaptation_configuration(exp1,opts1,problem1,refset,common_vars, fbest,xbest, &
                    refset_change, local_solver_var, size_dim_de, balance,ncounter, &
                    index1, index2, index, MaxSubSet, MaxSubSet2, hyper_x_L,hyper_x_U, ppp, nconst, xl_log, xu_log, &
                    fitnessfunction, nfuneval, 2, adapted)

              ! Same rule as the eSS branch above: no adaptation, no family
              ! switch, and no Gantt line claiming one.
              if (adapted .EQ. 1) then
                if ((opts1%globaloptions%global_solver(1:3) .EQ. 'eSS') .AND. (typemet .EQ. 0)) then
                  cputime1 = calctimeMPI(exp1,time%starttime)
                  CALL printganthyper(exp1,cputime1,1)
                end if

                ! DE SLAVES
                opts1%globaloptions%global_solver='DE'
                opts1%useroptions%nstuck_solution = 200
                CALL familyslave(exp1, 1)
              end if

           end if

            opts1%globaloptions%f_de=de_f
            opts1%globaloptions%cr_de=de_cr
            if (mt_str .EQ. 1) then
               opts1%globaloptions%mutation_de='best/1'
            else if (mt_str .EQ. 2) then
               opts1%globaloptions%mutation_de='best/2'
            else if (mt_str .EQ. 3) then
               opts1%globaloptions%mutation_de='rand/2'
            else
               opts1%globaloptions%mutation_de=''
            endif
        
            local_solver_var%n_minimum = 0
            local_solver_var%n_critical = opts1%localoptions%n2 
            opts1%localoptions%balance = balance
            if (typemet .EQ. 0) then
                cputime3 = calctimeMPI(exp1,time%starttime)
                CALL printadaptation(exp1, balance, size_dim, ncounter, cputime3, &
                      gsolver,mt_str,size_dim_de,de_f,de_cr)   
            end if
        end if
        pending_adaptation = 0
    end if
    
    
END SUBROUTINE adapt_slave

        
! ----------------------------------------------------------------------
! SUBROUTINES asynchronous_slave_cess
! ----------------------------------------------------------------------
SUBROUTINE asynchronous_slave_acess (exp1,opts1,problem1,refset,common_vars, nconst,BKS_M_x,BKS_M_f, &
    time,refset_change,fitnessfunction,xl_log,xu_log, nfuneval,  fbest, xbest, &
    ncounter_slave_recv_sol, ncounter_slave_send_sol, last_evals, bks_in_population_flag )
    IMPLICIT NONE
    TYPE(algorithm_common_vars), INTENT(INOUT) :: common_vars
    TYPE(time_ess), INTENT(INOUT) :: time
    TYPE(opts), INTENT(INOUT) :: opts1 
    TYPE(problem), INTENT(INOUT) :: problem1
    TYPE(C_PTR),  INTENT(INOUT) :: exp1
    TYPE(C_FUNPTR), INTENT(INOUT) :: fitnessfunction ! fobj
    INTEGER(C_LONG), INTENT(INOUT) :: nfuneval
    REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)),DIMENSION(:),ALLOCATABLE, INTENT(INOUT)  :: xl_log,xu_log
    INTEGER(C_LONG), INTENT(INOUT) :: last_evals
    INTEGER, INTENT(IN) :: nconst
    TYPE(Refsettype), INTENT(INOUT) :: refset
    REAL(KIND = SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:,:), ALLOCATABLE, INTENT(INOUT) :: BKS_M_x 
    REAL(KIND = SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: BKS_M_f
    REAL(KIND = SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE, INTENT(INOUT) ::  fbest, xbest 
    REAL(KIND = SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:,:), ALLOCATABLE :: serializedata, serializedatawindow
    TYPE(Refsettype) :: bestsol, candidate_from_Master
    REAL(KIND = SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE ::  dist_one
    REAL(KIND = SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: percentage
    REAL(KIND = SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:,:), ALLOCATABLE ::  candidate_from_Master_norm 
    REAL(KIND = SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:,:), ALLOCATABLE :: refset_norm, dist
    REAL(KIND = SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: f11, trans1, trans2
    INTEGER, DIMENSION(:), ALLOCATABLE :: indvect, indvect2
    INTEGER, DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: refset_change
    INTEGER :: DIMEN(2), DIMEN2(2), send, rest, flagreturn
    INTEGER, DIMENSION(:), ALLOCATABLE :: ind11,ind12,    indmin
    REAL(KIND = SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: cputime3,  calctimeMPI
    INTEGER :: i, position, max_coop(1)
    REAL(KIND = SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: threshold_imp
    INTEGER, INTENT(INOUT) :: ncounter_slave_recv_sol, ncounter_slave_send_sol
    INTEGER :: max_loc2(1)
    INTEGER, INTENT(INOUT) :: bks_in_population_flag 
    threshold_imp = 0.01d0
    
    
    ! NOTHING TO MIGRATE. create_refset returns a reference set of length
    ! zero when the run-time budget guard has latched, and the cooperative
    ! resize can shrink one to nothing while the run is going. Everything
    ! below indexes it: refset%fpen(1) at the send test, refset%x(:,1) into
    ! bestsol, and refset%*(dim_refset) on the receive path -- all of them
    ! reads and writes past the end of a zero-length allocation. There is
    ! nothing to send and nowhere to put what arrives, so say so and leave.
    ! The incumbent this slave holds is untouched by returning here.
    !
    ! Nested, not one .AND.: Fortran does not promise to stop at a false
    ! left operand, so size() would run on an unallocated descriptor.
    if (.NOT. ALLOCATED(refset%fpen)) RETURN
    if (size(refset%fpen) .LT. 1) RETURN

    CALL create_refset_empty ( bestsol, common_vars%nvar, opts1, nconst, 1 )
    CALL create_refset_empty ( candidate_from_Master, common_vars%nvar, opts1, nconst, 1 )
    ALLOCATE(serializedata(common_vars%sizeser, 1))
    ALLOCATE(serializedatawindow(common_vars%sizeser,1))

    ! SLAVE RECEIVE SOLUTION FROM MASTER   
    CALL returnwindowvalueslave(exp1, serializedatawindow, common_vars%sizeser, flagreturn)
    
    if (flagreturn .EQ. 1) then
        CALL deserializerefset(candidate_from_Master, common_vars%nvar, 1, serializedatawindow)  
        cputime3 = calctimeMPI(exp1,time%starttime)
        CALL printreceivedslave(exp1, candidate_from_Master%fpen(1), cputime3)    
        
        if ((candidate_from_Master%fpen(1) .LT.  fbest(1) ) .OR. ( candidate_from_Master%fpen(1) .LT. problem1%vtr(1) )) then
            cputime3 = calctimeMPI(exp1,time%starttime)       
            CALL calc_percentage( fbest(1) , candidate_from_Master%fpen(1) , percentage)           
            CALL printreceptioncompare( exp1, candidate_from_Master%fpen(1), fbest(1), percentage , cputime3, threshold_imp ) 
            cputime3 = calctimeMPI(exp1,time%starttime) 
            CALL printiterationcess(exp1, candidate_from_Master%fpen(1), nfuneval, cputime3, 0, 0)   
 
            ncounter_slave_recv_sol = ncounter_slave_recv_sol + 1           

            if (( common_vars%init_comm .EQ. 0 ) .OR.((opts1%globaloptions%global_solver(1:2) .EQ. 'DE'))) then
                CALL sort_refset(refset,opts1, indvect)
                refset_change = refset_change(indvect)

                refset%x(:,opts1%globaloptions%dim_refset) = candidate_from_Master%x(:,1)
                refset%f(opts1%globaloptions%dim_refset) = candidate_from_Master%f(1)
                refset%fpen(opts1%globaloptions%dim_refset) = candidate_from_Master%fpen(1)
                refset%penalty(opts1%globaloptions%dim_refset) = candidate_from_Master%penalty(1)
                if (nconst .GT. 0 ) then
                         refset%nlc(:,opts1%globaloptions%dim_refset) = candidate_from_Master%nlc(:,1)
                end if
                refset%cooperative(opts1%globaloptions%dim_refset ) = 1
                refset_change( opts1%globaloptions%dim_refset ) = 0
                position = opts1%globaloptions%dim_refset
                common_vars%init_comm = 1
            else 
                do i=1,opts1%globaloptions%dim_refset
                        if ( refset%cooperative(i) .EQ. 1  ) then
                          refset%x(:,i) = candidate_from_Master%x(:,1)
                          refset%f(i) = candidate_from_Master%f(1)
                          refset%fpen(i) = candidate_from_Master%fpen(1)
                          refset%penalty(i) = candidate_from_Master%penalty(1)
                          if (nconst .GT. 0 ) then
                                refset%nlc(:,i) = candidate_from_Master%nlc(:,1)
                          end if
                          refset_change( i ) = -100
                          position = i
                          EXIT
                       end if
               end do
            end if
! END NEW
            bks_in_population_flag = 0
            cputime3 = calctimeMPI(exp1,time%starttime)
            CALL printreplaceslavelog(exp1, candidate_from_Master%fpen(1), cputime3, position )                 
        else
            bks_in_population_flag = 1
            CALL printdiscardreceivedslave(exp1, candidate_from_Master%fpen(1), cputime3,  fbest(1)) 
        end if
        BKS_M_x = candidate_from_Master%x
        BKS_M_f = candidate_from_Master%fpen        
        
    end if
! END SLAVE RECEIVE SOLUTION FROM MASTER    
      
! SLAVE SEND SOLUTIONS TO MASTER
    send = 0
   
    CALL sort_refset(refset,opts1, indvect2)
    refset_change = refset_change(indvect2)
 
    if (refset%fpen(1) .LT.  BKS_M_f(1) ) then
        cputime3 = calctimeMPI(exp1,time%starttime)        
        CALL calc_percentage( BKS_M_f(1) , refset%fpen(1) , percentage) 
        if (percentage .ge. threshold_imp ) then
            send = 1
            ncounter_slave_send_sol = ncounter_slave_send_sol + 1
        end if
        CALL printcomparenewsolutionslavelog( exp1, refset%fpen(1), BKS_M_f(1), percentage , cputime3, threshold_imp ) 
    end if
    
    if (send .EQ. 1) then
        cputime3 = calctimeMPI(exp1,time%starttime)
        CALL printgant(exp1,cputime3,1) 
        last_evals = nfuneval
        bestsol%x(:,1) = refset%x(:,1)
        bestsol%fpen(1) = refset%fpen(1) 
        bestsol%f(1) = refset%f(1)
        bestsol%penalty(1) =  refset%penalty(1)
        if (nconst .GT. 0 ) then
            bestsol%nlc(:,1) = refset%nlc(:,1)
        end if 

        CALL serializerefset(bestsol, common_vars%nvar, 1, serializedata, rest ) 
        CALL sendbestsolutionslave (exp1, serializedata, common_vars%sizeser, common_vars%inititer)
        cputime3 = calctimeMPI(exp1,time%starttime)
        CALL printfinalsendslavelog( exp1 , bestsol%fpen(1) , cputime3)
        CALL printgant(exp1,cputime3,3)        

    end if
    
    
! END SLAVE SEND SOLUTIONS TO MASTER      
    if (ALLOCATED(indvect) )  DEALLOCATE(indvect)
    if (ALLOCATED(indvect2) ) DEALLOCATE(indvect2)
    CALL destroy_refsettype(bestsol)
    CALL destroy_refsettype(candidate_from_Master)
    IF (ALLOCATED(serializedatawindow) ) DEALLOCATE(serializedatawindow)
    IF (ALLOCATED(serializedata)) DEALLOCATE(serializedata)

    
END SUBROUTINE asynchronous_slave_acess


SUBROUTINE calc_percentage( fbest, candidate, percentage) 
    IMPLICIT NONE
    REAL(KIND = SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), INTENT(IN) :: fbest, candidate
    REAL(KIND = SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), INTENT(OUT) :: percentage
    REAL(KIND = SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: trans1, trans2
 
    if (((fbest .GT. 0 ) .AND. ( candidate .LT. 0 )) .OR. ((fbest .LT. 0 ) .AND. &
        (candidate .LT. 0) .AND. (fbest .GT. candidate))) then
        trans1=fbest+ABS(candidate)+1
        trans2=1
    else if ((( fbest .LT. 0  ) .AND. ( candidate .GT. 0))  &
        .OR. ((fbest .LT. 0 ) .AND. ( candidate .LT. 0) &
        .AND. (fbest .LT. candidate))) then
        trans1=1
        trans2=candidate+ABS(fbest)+1
    else
        trans1=fbest
        trans2=candidate
    end if
    
    percentage =((( trans1 - trans2 )  /  trans1 ) * 100d0 )
END SUBROUTINE calc_percentage
        

SUBROUTINE update_index_cooperative (aux_val_cooperative, refset, index_cooperative)
    IMPLICIT NONE
    CHARACTER(len = 2) :: typesearch
    INTEGER, DIMENSION(:), ALLOCATABLE :: indexfind
    TYPE(Refsettype), INTENT(INOUT) :: refset
    REAL(KIND = SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), INTENT(INOUT) :: aux_val_cooperative
    INTEGER,  INTENT(INOUT) :: index_cooperative
    
    typesearch = "LT"
    CALL find_in_vector(refset%fpen, aux_val_cooperative, indexfind, typesearch)
    CALL reajust_index(indexfind)
    index_cooperative = indexfind(1)
            
            
END SUBROUTINE   update_index_cooperative           





SUBROUTINE adaptation_configuration( exp1,opts1,problem1,refset,common_vars, fbest,xbest, &
    refset_change, local_solver_var, new_dim_refset, new_balance, new_counter_local, index1, index2, index,&
    MaxSubSet, MaxSubSet2, hyper_x_L, hyper_x_U, ppp, nconst, xl_log, xu_log, fitnessfunction, nfuneval, &
    gsolver, adapted)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nconst
    ! 0 when this routine returned without changing anything, 1 when it
    ! reconfigured the reference set and opts1. The caller switches the solver
    ! family on the strength of this call and must not do so on a no-op.
    INTEGER, INTENT(OUT) :: adapted
    INTEGER, INTENT(IN) :: gsolver
    TYPE(local_solver_help_vars), INTENT(INOUT) :: local_solver_var
    TYPE(algorithm_common_vars), INTENT(INOUT) :: common_vars
    TYPE(opts), INTENT(INOUT) :: opts1 
    TYPE(problem), INTENT(INOUT) :: problem1
    TYPE(C_PTR),  INTENT(INOUT) :: exp1
    TYPE(Refsettype), INTENT(INOUT) :: refset
    TYPE(Refsettype) :: refset_new 
    REAL(KIND = SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: fbest, xbest
    INTEGER, DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: refset_change
    INTEGER, DIMENSION(:), ALLOCATABLE :: refset_change_aux
    INTEGER, INTENT(INOUT) :: new_dim_refset, new_counter_local
    REAL(KIND = SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), INTENT(INOUT) :: new_balance
    REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:,:), ALLOCATABLE, INTENT(INOUT) :: hyper_x_L, hyper_x_U
    INTEGER :: auxsize
    REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), INTENT(INOUT) :: MaxSubSet, MaxSubSet2
    INTEGER, DIMENSION(:), ALLOCATABLE :: ncomb1
    INTEGER, DIMENSION(:,:), ALLOCATABLE :: ncomb2
    INTEGER, DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: index1, index2, index
    INTEGER, DIMENSION(:), ALLOCATABLE :: diff_index    
    REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: ppp
    INTEGER :: i,j
    INTEGER, DIMENSION(:), ALLOCATABLE :: indvect, indvect2, indvect3      
    REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE :: new_refset_member
    TYPE(outfuction) :: outfunct
    REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: xl_log, xu_log
    TYPE(C_FUNPTR), INTENT(INOUT) :: fitnessfunction ! fobj
    INTEGER(C_LONG), INTENT(INOUT) :: nfuneval
    INTEGER :: end1, includedata, exist_coop, minimum(1), counter_eval
    INTEGER :: nothing_to_rebuild

    adapted = 0

    ! THERE IS NOTHING TO REBUILD FROM, AND THAT IS NOT ALWAYS FATAL.
    !
    ! end1 is how many members of the current reference set survive into the
    ! resized one; it depends only on the two sizes, so it is computed HERE,
    ! before opts1 and the combination indices are rewritten, instead of
    ! after the eleven `1:end1` slices it protects. Below 1 -- which a
    ! reference set of length zero always is -- the eleven slices, the
    ! fallback copy of member 1 and the minloc that follows all index past
    ! the end of something.
    !
    ! This used to abort the job outright, and that undid the decision
    ! create_refset had just made: a slave whose budget guard has latched
    ! reaches here with an empty reference set BY DESIGN, and killing the
    ! job there threw away every cooperating process's answer. Same decision
    ! as create_refset, and literally the same function so the two cannot
    ! drift again: abort only when the run has no evaluable incumbent AND no
    ! budget has run out. Otherwise skip the adaptation -- nothing has been
    ! changed yet, so returning leaves the reference set, opts1 and
    ! refset_change exactly as they were, which is a configuration that
    ! still works.
    if ( new_dim_refset .LT. opts1%globaloptions%dim_refset) then
        end1 = new_dim_refset
    else
        end1 = opts1%globaloptions%dim_refset
    end if
    nothing_to_rebuild = 0
    if (end1 .LT. 1) nothing_to_rebuild = 1
    ! Nested, not one .AND.: Fortran does not short-circuit.
    if (.NOT. ALLOCATED(refset%fpen)) then
        nothing_to_rebuild = 1
    else
        if (size(refset%fpen) .LT. 1) nothing_to_rebuild = 1
    end if
    if (nothing_to_rebuild .EQ. 1) then
        if (run_has_no_evaluable_point(fbest(1))) CALL noevaluablepointabort(exp1)
        RETURN
    end if

    ! Past this point the routine rewrites opts1 and the reference set, so the
    ! caller may act on the new configuration. Nothing above it changed anything.
    adapted = 1

    CALL sort_refset(refset,opts1, indvect)
    refset_change = refset_change(indvect) 
        
    opts1%globaloptions%dim_refset = new_dim_refset
    opts1%localoptions%n2 = new_counter_local
    opts1%localoptions%balance = new_balance
  
    ! RECALC ANY VARS:
     IF (ALLOCATED(index1) )  THEN
             DEALLOCATE(index1)     
     ENDIF
     IF (ALLOCATED(index2) ) THEN
            DEALLOCATE(index2) 
     ENDIF
     IF (ALLOCATED(index) )   THEN
           DEALLOCATE(index)   
     END IF
     if (ALLOCATED(ppp) )  THEN   
           DEALLOCATE(ppp)
     ENDIF
     ALLOCATE(refset_change_aux(new_dim_refset))
     refset_change_aux(1:new_dim_refset) = 0
     if (ALLOCATED(hyper_x_L) ) THEN
           DEALLOCATE(hyper_x_L)
     endif
     if (ALLOCATED(hyper_x_U) ) then
           DEALLOCATE(hyper_x_U)    
     endif
     
     IF ( gsolver .EQ. 1 ) THEN
   !     IF ( gsolver .EQ. 1 ) THEN
           !print *, "ENTRAAAA ESS"
           ALLOCATE(ncomb1(opts1%globaloptions%dim_refset))
           ncomb1 = (/(i, i = 1, opts1%globaloptions%dim_refset)/)
           call nchoosek_fpar(ncomb1, 2, ncomb2)
           MaxSubSet = (REAL(opts1%globaloptions%dim_refset)**2d0 -REAL(opts1%globaloptions%dim_refset) )/2d0
           MaxSubSet2 = 2d0 * MaxSubSet
        !ELSE
        !   ALLOCATE(ncomb1(10))
        !   ncomb1 = (/(i, i = 1, 10)/)
        !   call nchoosek_fpar(ncomb1, 2, ncomb2)
        !   MaxSubSet = (REAL(10)**2d0 -REAL(10) )/2d0
        !   MaxSubSet2 = 2d0 * MaxSubSet
        !END IF
        CALL calc_indexes(ncomb1,ncomb2,index1,index2,index,diff_index,auxsize)
        CALL calc_ppp(auxsize,ppp,opts1%globaloptions%dim_refset,diff_index)
        CALL calc_hyper(common_vars%nvar, hyper_x_L, hyper_x_U, MaxSubSet, problem1%XU, problem1%XL ) 
         
        if (ALLOCATED(ncomb1))  THEN
                DEALLOCATE(ncomb1)
        endif
        if (ALLOCATED(ncomb2))  THEN
                DEALLOCATE(ncomb2)
        endif
        if (ALLOCATED(diff_index)) THEN
                DEALLOCATE(diff_index)
        endif
    END IF

    ! REBUILD REFSET. end1 was decided at the top of this routine, from the
    ! same two sizes -- new_dim_refset and opts1%globaloptions%dim_refset as it
    ! was ON ENTRY, before this routine overwrote it -- together with what to do
    ! when it comes out below 1.

    CALL create_refset_empty( refset_new, common_vars%nvar, opts1, nconst, new_dim_refset )
    refset_new%x(:,1:end1) = refset%x(:,1:end1)
    refset_new%f(1:end1) = refset%f(1:end1)
    refset_new%fpen(1:end1) = refset%fpen(1:end1)
    refset_new%penalty(1:end1) = refset%penalty(1:end1)
    if (nconst .GT. 0) then
        refset_new%nlc(:,1:end1) = refset%nlc(:,1:end1)
    end if
    refset_new%cooperative(1:end1) = refset%cooperative(1:end1)
    refset_change_aux(1:end1) = refset_change(1:end1)

    do i=end1+1,new_dim_refset
                outfunct%include = 0
                counter_eval = 0
                ! BOUNDED. This loop had no bound: it redrew and re-evaluated
                ! until ssm_evalfc called the point usable. Once the global
                ! budget guard is latched every evaluation is reported
                ! non-evaluable by design, so on saCeSS the slave never left
                ! here -- no output after the budget ran out and the queue wall
                ! killed the job (B2, maxtime 15: 181 s and still spinning,
                ! in a run of 2026-09-14). The same
                ! three-try bound as every other rejection loop in the library.
                do while ( (outfunct%include .EQ. 0) .AND. (counter_eval .LT. 3) )
                        counter_eval = counter_eval + 1
                        ALLOCATE(new_refset_member(common_vars%nvar))
                        CALL random_Vector_SEED(exp1,new_refset_member, common_vars%nvar, xl_log, xu_log)
                        CALL hpcopt_sampling_to_method(exp1, new_refset_member, common_vars%nvar)
                        outfunct = ssm_evalfc(exp1, fitnessfunction, new_refset_member, problem1, opts1, nconst, 0)
                        ! A point the guard skipped was never evaluated: it is not one.
                        if (outfunct%skipped .EQ. 0) nfuneval = nfuneval + 1
                        if (outfunct%include .eq. 1) then
                                refset_new%x(:,i) = outfunct%x
                                refset_new%f(i) = outfunct%value
                                refset_new%fpen(i) = outfunct%value_penalty
                                if (nconst .GT. 0) then 
                                        refset_new%nlc(:,i)=outfunct%nlc
                                end if
                                refset_new%penalty(i) = outfunct%pena
                        end if
                        CALL destroy_outfuction(outfunct)
                        IF (ALLOCATED(new_refset_member)) THEN
                                DEALLOCATE(new_refset_member)
                        ENDIF
                end do
                if (outfunct%include .EQ. 0) then
                        ! Three draws, none of them evaluable. Copy the best
                        ! member the refset already has rather than leave the
                        ! slot holding the DBL_MAX sentinel -- keeping that
                        ! value out of the reference set is the point of this
                        ! task, and a duplicate is a worse starting point, not
                        ! an invalid one.
                        refset_new%x(:,i)     = refset_new%x(:,1)
                        refset_new%f(i)       = refset_new%f(1)
                        refset_new%fpen(i)    = refset_new%fpen(1)
                        refset_new%penalty(i) = refset_new%penalty(1)
                        if (nconst .GT. 0) refset_new%nlc(:,i) = refset_new%nlc(:,1)
                end if
    end do
    minimum = minloc(refset_new%fpen)
    if ( refset_new%fpen(minimum(1)) .GT. fbest(1)) then
         outfunct = ssm_evalfc(exp1, fitnessfunction,xbest, problem1, opts1, nconst, 0)
         ! A point the guard skipped was never evaluated: it is not one.
         if (outfunct%skipped .EQ. 0) nfuneval = nfuneval + 1
         ! ONLY IF IT CAME BACK WITH A COST. include = 0 means the evaluation
         ! failed or the guard refused it, and outfunct%value is then the
         ! non-evaluable sentinel -- written here unconditionally, as it used
         ! to be, it put DBL_MAX into the reference set through the one door
         ! ssm_evalfc exists to keep shut, and overwrote a member that had a
         ! real cost in order to do it. Left alone, the slot keeps what the
         ! rebuild above already put there.
         if (outfunct%include .EQ. 1) then
             refset_new%x(:,new_dim_refset) = outfunct%x
             refset_new%f(new_dim_refset) = outfunct%value
             refset_new%fpen(new_dim_refset) = outfunct%value_penalty
             if (nconst .GT. 0)  then
                    refset_new%nlc(:,new_dim_refset)=outfunct%nlc
             end if
             refset_new%penalty(new_dim_refset) = outfunct%pena
         end if
         CALL destroy_outfuction(outfunct)
    end if
    
    CALL destroy_refsettype(refset)
    CALL create_refset_empty( refset, common_vars%nvar, opts1, nconst, new_dim_refset )
    refset%x = refset_new%x
    refset%f = refset_new%f
    refset%fpen = refset_new%fpen
    refset%penalty = refset_new%penalty
    if (nconst .GT. 0) then
            refset%nlc = refset_new%nlc
    end if
    refset%cooperative = refset_new%cooperative
    exist_coop = 1
    do i=1,new_dim_refset
        if (refset%cooperative(i) .EQ. 1) exist_coop = 0
    end do  
    if (exist_coop .EQ. 1) then 
            CALL sort_refset(refset,opts1, indvect3)
            refset%cooperative(new_dim_refset) = 1            
    end if
    IF (ALLOCATED(refset_change)) THEN
                DEALLOCATE(refset_change)
    ENDIF
    ALLOCATE(refset_change(new_dim_refset)) 
    refset_change = refset_change_aux

    CALL destroy_refsettype(refset_new)
     
    if (ALLOCATED(refset_change_aux)) THEN 
                DEALLOCATE(refset_change_aux)
    endif
    if (ALLOCATED(indvect3) ) THEN
                DEALLOCATE(indvect3)
    endif
    if (ALLOCATED(indvect)  ) THEN
                DEALLOCATE(indvect)
    endif
END SUBROUTINE adaptation_configuration




SUBROUTINE adaptation_threshold2 ( threshold, nrejects, nslaves )
    IMPLICIT NONE
    REAL(KIND = SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), INTENT(INOUT) :: threshold
    INTEGER, INTENT(INOUT) :: nrejects
    INTEGER, INTENT(IN) :: nslaves
    INTEGER :: diff
    REAL(KIND = SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: threshold_min


    threshold_min = 0.01d0
    

    if ( nrejects .GE. (nslaves-1) ) then
        threshold = threshold/2d0    
        nrejects = 0
    end if
    
    if ( threshold .LE. threshold_min ) then
        threshold = threshold_min
    end if
    
END SUBROUTINE adaptation_threshold2





SUBROUTINE hete_param_eSS (exp1, problem1, opts1, NPROC, dim_refset, idp,nvar)
      TYPE(problem), INTENT(INOUT) :: problem1
      TYPE(opts), INTENT(INOUT) :: opts1
      TYPE(C_PTR),  INTENT(INOUT) :: exp1
      INTEGER, INTENT(IN) :: NPROC, nvar
      INTEGER, INTENT(INOUT) :: dim_refset
      INTEGER :: ishete, coopera, hete, iscoop, SMALL_DIM_FREC_MIG,MEDIUM_DIM_FREC_MIG, BIG_DIM_FREC_MIG
      INTEGER, INTENT(IN) :: idp
      INTEGER :: idb
      REAL(KIND = SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: nnn(2),nn(1),polim(3), dim, nvar2


      if ( idp .GE. 0  )  then
           if ( MOD(idp,20) .EQ. 0 )  then
                dim = 1
                opts1%localoptions%n1 = 1
                opts1%localoptions%n2 = 1
                opts1%localoptions%balance = 0.0
            else if ( MOD(idp,20) .EQ. 1 )  then
                dim = 3
                opts1%localoptions%n1 = 1000
                opts1%localoptions%n2 = 1000
                opts1%localoptions%balance =  0.0
            else if ( MOD(idp,20) .EQ. 2 )  then
                dim = 5
                opts1%localoptions%n1 = 10
                opts1%localoptions%n2 = 10
                opts1%localoptions%balance = 0.25
            else if ( MOD(idp,20) .EQ. 3 )  then
                dim = 10
                opts1%localoptions%n1 = 20
                opts1%localoptions%n2 = 20
                opts1%localoptions%balance = 0.5
            else if ( MOD(idp,20) .EQ. 4 )  then
                dim = 15
                opts1%localoptions%n1 = 100
                opts1%localoptions%n2 = 100
                opts1%localoptions%balance = 0.25
            else if ( MOD(idp,20) .EQ. 5 )  then
                dim = 12
                opts1%localoptions%n1 = 1000
                opts1%localoptions%n2 = 1000
                opts1%localoptions%balance = 0.25
            else if ( MOD(idp,20) .EQ. 6 )  then
                dim = 7.5
                opts1%localoptions%n1 = 15
                opts1%localoptions%n2 = 15
                opts1%localoptions%balance = 0.25
            else if ( MOD(idp,20) .EQ. 7 )  then
                dim = 5
                opts1%localoptions%n1 = 7
                opts1%localoptions%n2 = 7
                opts1%localoptions%balance = 0.25
            else if ( MOD(idp,20) .EQ. 8 )  then
                dim = 2
                opts1%localoptions%n1 = 1000
                opts1%localoptions%n2 = 1000
                opts1%localoptions%balance = 0.0
            else if ( MOD(idp,20) .EQ. 9 ) then
                dim = 0.5
                opts1%localoptions%n1 = 1
                opts1%localoptions%n2 = 1
                opts1%localoptions%balance =  0.0
            else if ( MOD(idp,20) .EQ. 10 )  then
                dim = 1.5
                opts1%localoptions%n1 = 1
                opts1%localoptions%n2 = 1
                opts1%localoptions%balance = 1.0
            else if ( MOD(idp,20) .EQ. 11 )  then
                dim = 3.5
                opts1%localoptions%n1 = 4
                opts1%localoptions%n2 = 4
                opts1%localoptions%balance =  1.0
            else if ( MOD(idp,20) .EQ. 12 )  then
                dim = 5.5
                opts1%localoptions%n1 = 10
                opts1%localoptions%n2 = 10
                opts1%localoptions%balance = 0.1
            else if ( MOD(idp,20) .EQ. 13 )  then
                dim = 10.5
                opts1%localoptions%n1 = 20
                opts1%localoptions%n2 = 20
                opts1%localoptions%balance = 0.3
            else if ( MOD(idp,20) .EQ. 14 )  then
                dim = 15.5
                opts1%localoptions%n1 = 1000
                opts1%localoptions%n2 = 1000
                opts1%localoptions%balance = 0.2
            else if ( MOD(idp,20) .EQ. 15 )  then
                dim = 12.5
                opts1%localoptions%n1 = 10
                opts1%localoptions%n2 = 10
                opts1%localoptions%balance = 0.2
            else if ( MOD(idp,20) .EQ. 16 )  then
                dim = 8
                opts1%localoptions%n1 = 15
                opts1%localoptions%n2 = 15
                opts1%localoptions%balance = 0.75
            else if ( MOD(idp,20) .EQ. 17 )  then
                dim = 5.5
                opts1%localoptions%n1 = 1000
                opts1%localoptions%n2 = 1000
                opts1%localoptions%balance = 0.75
            else if ( MOD(idp,20) .EQ. 18 )  then
                dim = 2.2
                opts1%localoptions%n1 = 2
                opts1%localoptions%n2 = 2
                opts1%localoptions%balance = 1.0
            else if ( MOD(idp,20) .EQ. 19 ) then
                dim = 1
                opts1%localoptions%n1 = 1
                opts1%localoptions%n2 = 1
                opts1%localoptions%balance =  1.0
            end if
         else
                dim = 10d0
                opts1%localoptions%n1 = 10
                opts1%localoptions%n2 = 10
                opts1%localoptions%balance = 0.5d0
         end if
         CALL getbench(exp1,idb)
         if ( idb .EQ. 3 ) then
             nvar2= REAL(nvar,SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))/50d0
         else
             nvar2=nvar
         end if

         polim = (/  REAL(1.0d0,SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), &
                    REAL(-1.0d0,SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), &
            (-1d0) *dim * REAL( nvar2/1d0, KIND =SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) /)

         CALL SQUARE_ROOTS_POLINOM(polim, nnn)
         nn = maxval(nnn, MASK = nnn .GT. 0)
         dim_refset = CEILING(nn(1))
         if ( dim_refset .LT. 5 ) dim_refset=5
         opts1%globaloptions%dim_refset = dim_refset


         CALL updatenp(exp1, dim_refset)
        opts1%globaloptions%global_solver="eSS"
        CALL familyslave(exp1, 0) 
        opts1%globaloptions%f_de=-1
        opts1%globaloptions%cr_de=-1
        opts1%globaloptions%mutation_de=""

    END SUBROUTINE

! ----------------------------------------------------------------------
! SUBROUTINES hete_param_eSS2
! ----------------------------------------------------------------------
    SUBROUTINE hete_param_eSS2 (exp1, problem1, opts1, NPROC, dim_refset, idp2, nvar )
      IMPLICIT NONE
      TYPE(problem), INTENT(INOUT) :: problem1
      TYPE(opts), INTENT(INOUT) :: opts1 
      TYPE(C_PTR),  INTENT(INOUT) :: exp1
      INTEGER, INTENT(IN) :: NPROC, idp2, nvar
      INTEGER, INTENT(INOUT) :: dim_refset
      INTEGER :: ishete, coopera, hete, iscoop, SMALL_DIM_FREC_MIG, MEDIUM_DIM_FREC_MIG, BIG_DIM_FREC_MIG
      INTEGER :: idp, idb
      REAL(KIND = SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: nnn(2), nn(1),polim(3), dim, nvar2
    

            
      idp = idp2
      idp = idp - 1
      if ( idp .GE. 0  )  then     
          if ( MOD(idp, 20) .EQ. 0 )  then
               dim = 1
               opts1%localoptions%n1 = 1
               opts1%localoptions%n2 = 1
               opts1%localoptions%balance = 0.0
           else if ( MOD(idp,20) .EQ. 1 )  then
               dim = 3
               opts1%localoptions%n1 = 1000
               opts1%localoptions%n2 = 1000
               opts1%localoptions%balance =  0.0
           else if ( MOD(idp,20) .EQ. 2 )  then
               dim = 5
               opts1%localoptions%n1 = 10
               opts1%localoptions%n2 = 10
               opts1%localoptions%balance = 0.25
           else if ( MOD(idp,20) .EQ. 3 )  then
               dim = 10
               opts1%localoptions%n1 = 20
               opts1%localoptions%n2 = 20
               opts1%localoptions%balance = 0.5
           else if ( MOD(idp,20) .EQ. 4 )  then
               dim = 15
               opts1%localoptions%n1 = 100
               opts1%localoptions%n2 = 100
               opts1%localoptions%balance = 0.25
           else if ( MOD(idp,20) .EQ. 5 )  then
               dim = 12
               opts1%localoptions%n1 = 1000
               opts1%localoptions%n2 = 1000
               opts1%localoptions%balance = 0.25
           else if ( MOD(idp,20) .EQ. 6 )  then
               dim = 7.5
               opts1%localoptions%n1 = 15
               opts1%localoptions%n2 = 15
               opts1%localoptions%balance = 0.25
           else if ( MOD(idp,20) .EQ. 7 )  then
               dim = 5
               opts1%localoptions%n1 = 7
               opts1%localoptions%n2 = 7
               opts1%localoptions%balance = 0.25
           else if ( MOD(idp,20) .EQ. 8 )  then
               dim = 2
               opts1%localoptions%n1 = 1000
               opts1%localoptions%n2 = 1000
               opts1%localoptions%balance = 0.0
           else if ( MOD(idp,20) .EQ. 9 ) then
               dim = 0.5
               opts1%localoptions%n1 = 1
               opts1%localoptions%n2 = 1
               opts1%localoptions%balance =  0.0
           else if ( MOD(idp,20) .EQ. 10 )  then
                dim = 1.5
                opts1%localoptions%n1 = 1
                opts1%localoptions%n2 = 1
                opts1%localoptions%balance = 1.0
           else if ( MOD(idp,20) .EQ. 11 )  then
                dim = 3.5
                opts1%localoptions%n1 = 4
                opts1%localoptions%n2 = 4
                opts1%localoptions%balance =  1.0
           else if ( MOD(idp,20) .EQ. 12 )  then
                dim = 5.5
                opts1%localoptions%n1 = 10
                opts1%localoptions%n2 = 10
                opts1%localoptions%balance = 0.1
           else if ( MOD(idp,20) .EQ. 13 )  then
                dim = 10.5
                opts1%localoptions%n1 = 20
                opts1%localoptions%n2 = 20
                opts1%localoptions%balance = 0.3
           else if ( MOD(idp,20) .EQ. 14 )  then
                dim = 15.5
                opts1%localoptions%n1 = 1000
                opts1%localoptions%n2 = 1000
                opts1%localoptions%balance = 0.2
           else if ( MOD(idp,20) .EQ. 15 )  then
                dim = 12.5
                opts1%localoptions%n1 = 10
                opts1%localoptions%n2 = 10
                opts1%localoptions%balance = 0.2
           else if ( MOD(idp,20) .EQ. 16 )  then
                dim = 8
                opts1%localoptions%n1 = 15
                opts1%localoptions%n2 = 15
                opts1%localoptions%balance = 0.75
           else if ( MOD(idp,20) .EQ. 17 )  then
                dim = 5.5
                opts1%localoptions%n1 = 1000
                opts1%localoptions%n2 = 1000
                opts1%localoptions%balance = 0.75
           else if ( MOD(idp,20) .EQ. 18 )  then
                dim = 2.2
                opts1%localoptions%n1 = 2
                opts1%localoptions%n2 = 2
                opts1%localoptions%balance = 1.0
           else if ( MOD(idp,20) .EQ. 19 ) then
                dim = 1
                opts1%localoptions%n1 = 1
                opts1%localoptions%n2 = 1
                opts1%localoptions%balance =  1.0
           end if

       else
                dim = 10d0
                opts1%localoptions%n2 = 10
                opts1%localoptions%balance = 0.5d0
        end if
        
         CALL getbench(exp1,idb)
         if ( idb .EQ. 3 ) then
             nvar2= REAL(nvar,SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))/50d0
         else
             nvar2=nvar
         end if

         polim = (/  REAL(1.0d0,SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), &
                    REAL(-1.0d0,SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), &
           (-1d0) *dim * REAL( nvar2/1d0, KIND = SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) /)                
           CALL SQUARE_ROOTS_POLINOM(polim, nnn)
           nn = maxval(nnn, MASK = nnn .GT. 0)
           dim_refset = CEILING(nn(1))          
        if ( dim_refset .LT. 5 ) dim_refset=5
        opts1%globaloptions%dim_refset = dim_refset

           
        CALL updatenp(exp1, dim_refset)
        opts1%globaloptions%global_solver="eSS"
        CALL familyslave(exp1, 0)
        opts1%globaloptions%f_de=-1
        opts1%globaloptions%cr_de=-1
        opts1%globaloptions%mutation_de=""
    
    END SUBROUTINE hete_param_eSS2


! ----------------------------------------------------------------------
! SUBROUTINE generate_settings_coshade
! ----------------------------------------------------------------------
    SUBROUTINE generate_settings_coshade(exp1, n2_lower, n2_upper, balance_lower, balance_upper, &
                                         maxevals_lower, maxevals_upper, n2, balance, max_evals, solver)
        IMPLICIT NONE
        TYPE(C_PTR), INTENT(INOUT) :: exp1
        INTEGER, INTENT(IN) :: n2_lower, n2_upper          ! FIX: was INTEGER(IN), the INTENT was missing
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), INTENT(IN) :: balance_lower, balance_upper
        INTEGER, INTENT(IN) :: maxevals_lower, maxevals_upper
        INTEGER, INTENT(INOUT) :: n2, max_evals
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), INTENT(INOUT) :: balance
        CHARACTER(kind=C_CHAR, len=20), INTENT(INOUT) :: solver  
        INTEGER :: id_solver
 
        ! rand_index, not CEILING(r*span): CEILING gives 0 when the generator
        ! returns exactly 0.0 -- gsl_rng_uniform can -- and span for every r in the
        ! top 1/span of the range, so the old form reached n2_lower only on r == 0
        ! and overshot n2_upper by one. rand_index returns 1..span and the -1 maps
        ! that onto n2_lower..n2_upper.
        n2 = n2_lower + rand_index(RETURN_RANDOM_NUMBER(exp1), n2_upper - n2_lower + 1) - 1
 
        balance = balance_lower + RETURN_RANDOM_NUMBER(exp1) * (balance_upper - balance_lower) 
 
        ! Same off-by-one as n2 above, same fix. The REAL() the old comment here
        ! asked for is no longer needed: rand_index takes the span as an INTEGER.
        max_evals = maxevals_lower + &
                    rand_index(RETURN_RANDOM_NUMBER(exp1), maxevals_upper - maxevals_lower + 1) - 1
 
        ! D-B: the <solver> the input configured wins. The draw below is the
        ! fallback for a run that configured none -- it used to run for every
        ! slave regardless, so <local_options><solver> was inert in coshade and
        ! no coshade result could be attributed to a local solver.
        ! solver_is_configured, not LEN_TRIM: an absent <solver> reaches Fortran
        ! as a NUL in byte 1, whose LEN_TRIM is 1, not 0.
        if (.NOT. solver_is_configured(solver)) then
            ! 1..5 from the helper, shifted to the 0..4 the solver table is keyed on.
            id_solver = rand_index(RETURN_RANDOM_NUMBER(exp1), 5) - 1
 
            solver = ''                      ! FIX: clear before assigning
            if (id_solver .EQ. 0) then
                solver = 'dhc'
            else if (id_solver .EQ. 1) then
                solver = 'nlopt.SBPLX'
            else if (id_solver .EQ. 2) then
                solver = 'nlopt.BOBYQA'
            else if (id_solver .EQ. 3) then
                solver = 'nlopt.PRAXIS'
            else if (id_solver .EQ. 4) then
                solver = 'cmaes'
            end if
        end if
 
    END SUBROUTINE generate_settings_coshade
 
 
! ----------------------------------------------------------------------
! SUBROUTINE init_coshade_settings
! ----------------------------------------------------------------------
    SUBROUTINE init_coshade_settings(exp1, problem1, opts1, NPROC, dim_refset, idp2, nvar)
        IMPLICIT NONE
        TYPE(problem), INTENT(INOUT) :: problem1
        TYPE(opts), INTENT(INOUT) :: opts1
        TYPE(C_PTR), INTENT(INOUT) :: exp1
        INTEGER, INTENT(IN) :: NPROC, idp2, nvar
        INTEGER, INTENT(INOUT) :: dim_refset
        INTEGER :: selected_strategy
        LOGICAL :: configured_solver
 
        ! FIX: was 'idp' (an undeclared variable); it must be the 'idp2' argument
 
        ! Asked BEFORE the call: afterwards the buffer holds a solver name
        ! either way and the two cases are indistinguishable.
        configured_solver = solver_is_configured(opts1%localoptions%solver)
 
        ! 1..3 from the helper, shifted to the 0..2 the strategy table is keyed on.
        selected_strategy = rand_index(RETURN_RANDOM_NUMBER(exp1), 3) - 1
 
            ! intense
            if (selected_strategy .EQ. 0) then
                ! FIX: the CALL was missing on every invocation of generate_settings_coshade
                CALL generate_settings_coshade(exp1, 1, 5, 0.01d0, 0.1d0, nvar, 100*nvar, &
                                               opts1%localoptions%n2, &
                                               opts1%localoptions%balance, &
                                               opts1%localoptions%local_solver_var%evals_per_iter, &
                                               opts1%localoptions%solver)
            ! average
            else if (selected_strategy .EQ. 1) then
                CALL generate_settings_coshade(exp1, 5, 20, 0.01d0, 0.25d0, nvar, 10*nvar, &
                                               opts1%localoptions%n2, &
                                               opts1%localoptions%balance, &
                                               opts1%localoptions%local_solver_var%evals_per_iter, &
                                               opts1%localoptions%solver)
            ! diverse
            else if (selected_strategy .EQ. 2) then
                CALL generate_settings_coshade(exp1, 20, 1000, 0.1d0, 0.5d0, 100, 5*nvar, &
                                               opts1%localoptions%n2, &
                                               opts1%localoptions%balance, &
                                               opts1%localoptions%local_solver_var%evals_per_iter, &
                                               opts1%localoptions%solver)
            end if  ! FIX: the if over selected_strategy was left unclosed

        ! Where this process's local solver came from. Without it a run with a
        ! configured <solver> and a run with none produce the same log, and the
        ! per-slave pick -- the whole point of the roulette -- is invisible.
        if (configured_solver) then
            WRITE(*,'(A,I0,A)') "ID[", idp2, "] Local solver: "// &
                opts1%localoptions%solver(1:solver_name_len(opts1%localoptions%solver))//" (configured)"
        else
            WRITE(*,'(A,I0,A)') "ID[", idp2, "] Local solver: roulette ("// &
                opts1%localoptions%solver(1:solver_name_len(opts1%localoptions%solver))//")"
        end if

     	opts1%localoptions%n1 = opts1%localoptions%n2
		

        CALL updatenp(exp1, dim_refset)
        opts1%globaloptions%global_solver = "LSHADE"
        CALL familyslave(exp1, 1)
 
    END SUBROUTINE init_coshade_settings


! ----------------------------------------------------------------------
! SUBROUTINES hete_param_DE2
! ----------------------------------------------------------------------
    SUBROUTINE hete_param_DE2 (exp1, problem1, opts1, NPROC, dim_refset, idp2, nvar )
    IMPLICIT NONE
    TYPE(problem), INTENT(INOUT) :: problem1
    TYPE(opts), INTENT(INOUT) :: opts1 
    TYPE(C_PTR),  INTENT(INOUT) :: exp1
    INTEGER, INTENT(IN) :: NPROC, idp2, nvar
    INTEGER :: nvar3
    INTEGER, INTENT(INOUT) :: dim_refset
    INTEGER :: ishete, coopera, hete, iscoop
    INTEGER :: idp, idb
    REAL(KIND = SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: dim
    
    if (nvar .GT. 50) then
        nvar3=50
    else
        nvar3=nvar
    end if
        
    idp = idp2 - 1
    if ( idp .GE. 0  )  then     
           if ( MOD(idp,20) .EQ. 0 )  then
                dim = 1
                opts1%localoptions%n1 = 1
                opts1%localoptions%n2 = 1
                opts1%localoptions%balance = 0.0
		        opts1%globaloptions%mutation_de='best/2'
		opts1%globaloptions%f_de=0.9d0
		opts1%globaloptions%cr_de=0.8d0

            else if ( MOD(idp,20) .EQ. 1 )  then
                dim = 2
                opts1%localoptions%n1 = 1000
                opts1%localoptions%n2 = 1000
                opts1%localoptions%balance =  0.0
		opts1%globaloptions%mutation_de='best/1'
		opts1%globaloptions%f_de=0.7d0
		opts1%globaloptions%cr_de=0.9d0

            else if ( MOD(idp,20) .EQ. 2 )  then
                dim = 3
                opts1%localoptions%n1 = 10
                opts1%localoptions%n2 = 10
                opts1%localoptions%balance = 0.25
		opts1%globaloptions%mutation_de='best/2'
		opts1%globaloptions%f_de=0.5d0
		opts1%globaloptions%cr_de=0.9d0

            else if ( MOD(idp,20) .EQ. 3 )  then
                dim = 1
                opts1%localoptions%n1 = 20
                opts1%localoptions%n2 = 20
                opts1%localoptions%balance = 0.5
		opts1%globaloptions%mutation_de='best/1'
		opts1%globaloptions%f_de=0.9d0
		opts1%globaloptions%cr_de=0.9d0

            else if ( MOD(idp,20) .EQ. 4 )  then
                dim = 2
                opts1%localoptions%n1 = 100
                opts1%localoptions%n2 = 100
                opts1%localoptions%balance = 0.25
		opts1%globaloptions%mutation_de='best/2'
		opts1%globaloptions%f_de=0.7d0
		opts1%globaloptions%cr_de=0.7d0

            else if ( MOD(idp,20) .EQ. 5 )  then
                dim = 3
                opts1%localoptions%n1 = 1000
                opts1%localoptions%n2 = 1000
                opts1%localoptions%balance = 0.25
		opts1%globaloptions%mutation_de='best/1'
		opts1%globaloptions%f_de=0.5d0
		opts1%globaloptions%cr_de=0.7d0

            else if ( MOD(idp,20) .EQ. 6 )  then
                dim = 1
                opts1%localoptions%n1 = 15
                opts1%localoptions%n2 = 15
                opts1%localoptions%balance = 0.25
		opts1%globaloptions%mutation_de='best/2'
		opts1%globaloptions%f_de=0.9d0
		opts1%globaloptions%cr_de=0.7d0

            else if ( MOD(idp,20) .EQ. 7 )  then
                dim = 2
                opts1%localoptions%n1 = 7
                opts1%localoptions%n2 = 7
                opts1%localoptions%balance = 0.25
		opts1%globaloptions%mutation_de='best/1'
		opts1%globaloptions%f_de=0.7d0
		opts1%globaloptions%cr_de=0.5d0

            else if ( MOD(idp,20) .EQ. 8 )  then
                dim = 3
                opts1%localoptions%n1 = 1000
                opts1%localoptions%n2 = 1000
                opts1%localoptions%balance = 0.0
		opts1%globaloptions%mutation_de='best/2'
		opts1%globaloptions%f_de=0.5d0
		opts1%globaloptions%cr_de=0.5d0

            else if ( MOD(idp,20) .EQ. 9 ) then
                dim = 1
                opts1%localoptions%n1 = 1
                opts1%localoptions%n2 = 1
                opts1%localoptions%balance =  0.0
		opts1%globaloptions%mutation_de='best/1'
		opts1%globaloptions%f_de=0.9d0
		opts1%globaloptions%cr_de=0.5d0

            else if ( MOD(idp,20) .EQ. 10 )  then
                dim = 0.75
                opts1%localoptions%n1 = 1
                opts1%localoptions%n2 = 1
                opts1%localoptions%balance = 1.0
                opts1%globaloptions%mutation_de='best/1'
                opts1%globaloptions%f_de=0.9d0
                opts1%globaloptions%cr_de=0.8d0
            else if ( MOD(idp,20) .EQ. 11 )  then
                dim = 1.75
                opts1%localoptions%n1 = 4
                opts1%localoptions%n2 = 4
                opts1%localoptions%balance =  1.0
                opts1%globaloptions%mutation_de='best/2'
                opts1%globaloptions%f_de=0.7d0
                opts1%globaloptions%cr_de=0.9d0
            else if ( MOD(idp,20) .EQ. 12 )  then
                dim = 2.75
                opts1%localoptions%n1 = 10
                opts1%localoptions%n2 = 10
                opts1%localoptions%balance = 0.1
                opts1%globaloptions%mutation_de='best/1'
                opts1%globaloptions%f_de=0.5d0
                opts1%globaloptions%cr_de=0.9d0
            else if ( MOD(idp,20) .EQ. 13 )  then
                dim = 0.75
                opts1%localoptions%n1 = 20
                opts1%localoptions%n2 = 20
                opts1%localoptions%balance = 0.3
                opts1%globaloptions%mutation_de='best/2'
                opts1%globaloptions%f_de=0.9d0
                opts1%globaloptions%cr_de=0.9d0
            else if ( MOD(idp,20) .EQ. 14 )  then
                dim = 1.75
                opts1%localoptions%n1 = 1000
                opts1%localoptions%n2 = 1000
                opts1%localoptions%balance = 0.2
                opts1%globaloptions%mutation_de='best/1'
                opts1%globaloptions%f_de=0.7d0
                opts1%globaloptions%cr_de=0.7d0
            else if ( MOD(idp,20) .EQ. 15 )  then
                dim = 2.75
                opts1%localoptions%n1 = 10
                opts1%localoptions%n2 = 10
                opts1%localoptions%balance = 0.2
                opts1%globaloptions%mutation_de='best/2'
                opts1%globaloptions%f_de=0.5d0
                opts1%globaloptions%cr_de=0.7d0

            else if ( MOD(idp,20) .EQ. 16 )  then
                dim = 0.75
                opts1%localoptions%n1 = 15
                opts1%localoptions%n2 = 15
                opts1%localoptions%balance = 0.75
                opts1%globaloptions%mutation_de='best/1'
                opts1%globaloptions%f_de=0.9d0
                opts1%globaloptions%cr_de=0.7d0
            else if ( MOD(idp,20) .EQ. 17 )  then
                dim = 1.75
                opts1%localoptions%n1 = 1000
                opts1%localoptions%n2 = 1000
                opts1%localoptions%balance = 0.75
                opts1%globaloptions%mutation_de='best/2'
                opts1%globaloptions%f_de=0.7d0
                opts1%globaloptions%cr_de=0.5d0
            else if ( MOD(idp,20) .EQ. 18 )  then
                dim = 2.75
                opts1%localoptions%n1 = 2
                opts1%localoptions%n2 = 2
                opts1%localoptions%balance = 1.0
                opts1%globaloptions%mutation_de='best/1'
                opts1%globaloptions%f_de=0.5d0
                opts1%globaloptions%cr_de=0.5d0
            else if ( MOD(idp,20) .EQ. 19 ) then
                dim = 0.75
                opts1%localoptions%n1 = 1
                opts1%localoptions%n2 = 1
                opts1%localoptions%balance =  1.0
                opts1%globaloptions%mutation_de='best/2'
                opts1%globaloptions%f_de=0.9d0
                opts1%globaloptions%cr_de=0.5d0
            end if


    else
                dim = 5
                opts1%localoptions%n2 = 10
                opts1%localoptions%balance = 0.5d0
		opts1%globaloptions%mutation_de='rand/2'
		opts1%globaloptions%f_de=0.9d0
		opts1%globaloptions%cr_de=0.8d0
    end if
        
    dim_refset = CEILING(dim*nvar3)
    ! DE_MIN_POPULATION (6), not 5: combine_differential_evolution needs the
    ! member and five distinct donors. A DE slave given 5 or less -- rank 1
    ! (dim 1) at nvar <= 5, the 0.75 profiles at nvar <= 6 -- hung in its first
    ! generation, unless its initial population kept no point at all; that one
    ! only reports 6 members instead of 5 now.
    if ( dim_refset .LT. DE_MIN_POPULATION ) dim_refset = DE_MIN_POPULATION
    opts1%globaloptions%dim_refset = dim_refset

           
    CALL updatenp(exp1, dim_refset)
    opts1%globaloptions%global_solver="DE"
    opts1%useroptions%nstuck_solution = 200 
    CALL familyslave(exp1, 1)
    
   END SUBROUTINE hete_param_DE2



   
! ----------------------------------------------------------------------    
! SUBROUTINES create_refset_local
! ----------------------------------------------------------------------    
   SUBROUTINE CONFIGURE_SLAVES(exp1, problem1, opts1, NPROC, dim_refset, idp, nvar)
    IMPLICIT NONE
    TYPE(problem), INTENT(INOUT) :: problem1
    TYPE(opts), INTENT(INOUT) :: opts1 
    TYPE(C_PTR),  INTENT(INOUT) :: exp1
    INTEGER, INTENT(IN) :: NPROC, idp, nvar
    INTEGER, INTENT(INOUT) :: dim_refset 
    INTEGER :: rank_de

    rank_de = INT(NPROC/ 2d0)

    if ( idp .LE. rank_de ) then
       CALL hete_param_DE2  (exp1, problem1, opts1, NPROC, dim_refset, idp, nvar )
    else
       CALL hete_param_eSS2 (exp1, problem1, opts1, NPROC, dim_refset, idp, nvar )
    endif
   
   END SUBROUTINE CONFIGURE_SLAVES


! ----------------------------------------------------------------------    
! SUBROUTINES create_refset_local
! ----------------------------------------------------------------------    
   SUBROUTINE create_refset_local ( exp1, problem1, opts1, refsetglobal, refset, nvar, nconst, tam )
        IMPLICIT NONE
        TYPE(C_PTR), INTENT(INOUT) :: exp1
        TYPE(opts), INTENT(INOUT) :: opts1
        TYPE(Refsettype), INTENT(INOUT) :: refsetglobal, refset
        TYPE(Refsettype) :: refsetlocal
        INTEGER, INTENT(IN) :: nvar, nconst, tam
        INTEGER :: cond, iscoop, cond2, ishete
        TYPE(problem), INTENT(IN) :: problem1

        
        ! Initialize Refset
        ALLOCATE(refset%x(nvar,tam))
        refset%x = refset%x * REAL(0.0d0,SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))
        ALLOCATE(refset%f(tam))
        refset%f = refset%f * REAL(0.0d0,SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))
        ALLOCATE(refset%fpen(tam))
        refset%fpen = refset%fpen *REAL(0.0d0,SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))
        ALLOCATE(refset%penalty(tam))
        refset%penalty = refset%penalty * REAL(0.0d0,SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))
        if (nconst .GT. 0) then
            ALLOCATE(refset%nlc(nconst,tam))
            refset%nlc = refset%nlc * REAL(0.0d0,SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))              
        end if
             
          CALL cooperativebcastelement(exp1, refsetglobal%x, nvar*opts1%globaloptions%dim_refset)
            CALL cooperativebcastelement(exp1, refsetglobal%f, opts1%globaloptions%dim_refset);
            CALL cooperativebcastelement(exp1, refsetglobal%fpen, opts1%globaloptions%dim_refset);
            CALL cooperativebcastelement(exp1, refsetglobal%penalty, opts1%globaloptions%dim_refset);     
            if (nconst .GT. 0) then
                CALL cooperativebcastelement(exp1, refsetglobal%nlc, opts1%globaloptions%dim_refset*nconst); 
            end if  
                
            refset%x =  refsetglobal%x(:,1:opts1%globaloptions%dim_refset)
            refset%f =  refsetglobal%f(1:opts1%globaloptions%dim_refset)
            refset%fpen =  refsetglobal%fpen(1:opts1%globaloptions%dim_refset)
            refset%penalty =  refsetglobal%penalty(1:opts1%globaloptions%dim_refset)
            if (nconst .GT. 0) then
                refset%nlc =  refsetglobal%nlc(:,1:opts1%globaloptions%dim_refset)
            end if              

        
        opts1%globaloptions%dim_refset = tam
        
        CALL destroy_refsettype(refsetlocal)
   END SUBROUTINE create_refset_local   
   
   


! ----------------------------------------------------------------------
! SUBROUTINES add_vect_proc
! ----------------------------------------------------------------------
SUBROUTINE add_vect_proc(vector_proc, id) 
        INTEGER, DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: vector_proc
        INTEGER, INTENT(INOUT) :: id
        INTEGER ,DIMENSION(:), ALLOCATABLE :: auxvect
        INTEGER :: DIM1, i, contador

        DIM1 = size( vector_proc )
        contador = 2
        
        ALLOCATE(auxvect(DIM1))

        do i=1, DIM1
              if  (vector_proc(i) .NE. id ) then 
                      auxvect(contador) =vector_proc(i)
                      contador = contador + 1
              else
                  auxvect(1) = id
              end if
        end do

        CALL MOVE_ALLOC( auxvect , vector_proc)
        

END SUBROUTINE


! ----------------------------------------------------------------------
! SUBROUTINES check_duplicated_replace
! ----------------------------------------------------------------------     
    SUBROUTINE unique_solution (problem1, XVAR, FVAR, nvar )
            TYPE(problem), INTENT(IN) :: problem1
            REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:,:), ALLOCATABLE, INTENT(INOUT) :: XVAR
            REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: FVAR
            REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:,:), ALLOCATABLE:: XVAR_L
            REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE :: FVAR_L            
            INTEGER, INTENT(IN) :: nvar
            INTEGER, DIMENSION(:), ALLOCATABLE :: index_delete
            INTEGER :: i, j, contador, contadorlocal
            
            ALLOCATE(index_delete( size(FVAR) ))
            
            contador=0
            do i=1,size(FVAR)
                contadorlocal = 0
                if ( (i+1) .NE. size(FVAR) ) then
                    do j=i+1,size(FVAR)
                        if ( FVAR(i) .NE. FVAR(j) ) then
                            contadorlocal = contadorlocal + 1
                        end if
                    end do
                
                    if ( (size(FVAR) - i ) .EQ. contadorlocal) then
                        index_delete(i) = 0
                    else
                        index_delete(i) = 1
                        contador = contador + 1
                    end if
                
                else 
                    index_delete(i) = 0
                end if
            end do
            
            ALLOCATE(XVAR_L(nvar, size(index_delete) - contador))
            ALLOCATE(FVAR_L(size(index_delete) - contador))
            
            contador = 1
            
            do i=1,size(FVAR)
                if ( index_delete(i) .NE. 1 ) then
                    XVAR_L(:,contador) = XVAR(:,i)
                    FVAR_L(contador) = FVAR(i)
                    contador = contador + 1                    
                end if
            end do
            
            
            CALL MOVE_ALLOC(XVAR_L,XVAR)
            CALL MOVE_ALLOC(FVAR_L,FVAR)
            
            DEALLOCATE(index_delete)
            
    END SUBROUTINE unique_solution   
    
   
! ----------------------------------------------------------------------
! SUBROUTINES initoldbestvars
! ----------------------------------------------------------------------  
    SUBROUTINE initoldbestvars(oldbestx,oldfbest,nvar) 
        IMPLICIT NONE
        INTEGER, INTENT(IN) :: nvar
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:,:), ALLOCATABLE, INTENT(INOUT) :: oldbestx
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: oldfbest     
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: INF

        CALL setdblmax(INF)

        ALLOCATE(oldbestx(nvar,1))
        ALLOCATE(oldfbest(1))
        oldbestx=0
        oldfbest=INF
    
    END SUBROUTINE initoldbestvars  
    
    
! ----------------------------------------------------------------------
! SUBROUTINES create_migration_master
! ----------------------------------------------------------------------  
    SUBROUTINE create_migration_master(migration_master,NPROC) 
        IMPLICIT NONE
        INTEGER, INTENT(IN) :: NPROC
        INTEGER :: i
        TYPE(master_migration), INTENT(INOUT) :: migration_master
        
        ALLOCATE(migration_master%vector_proc(NPROC-1))
        do i=1,NPROC-1
                migration_master%vector_proc(i) = i
        end do 
        
        ALLOCATE(migration_master%ocurrences_send(NPROC))
        migration_master%ocurrences_send=0
    
    END SUBROUTINE create_migration_master     
   
    
! ----------------------------------------------------------------------
! SUBROUTINES create_migration_master
! ----------------------------------------------------------------------  
    SUBROUTINE destroy_migration_master(migration_master) 
        IMPLICIT NONE
        TYPE(master_migration), INTENT(INOUT) :: migration_master
        
        IF (ALLOCATED(migration_master%ocurrences_send))  DEALLOCATE(migration_master%ocurrences_send)
        IF (ALLOCATED(migration_master%vector_proc)) DEALLOCATE(migration_master%vector_proc)
    
    END SUBROUTINE destroy_migration_master     
    
    
    
    

! ----------------------------------------------------------------------
! SUBROUTINES asynchronous_acess_dist
! ----------------------------------------------------------------------
SUBROUTINE asynchronous_acess_dist(exp1,opts1,problem1,refset,sizeser,nvar,nconst,oldbestx,oldfbest,&
                                                        fbest,xbest,init,idp, starttime, refset_change)
    TYPE(opts), INTENT(IN) :: opts1
    TYPE(problem), INTENT(INOUT) :: problem1
    TYPE(C_PTR),  INTENT(INOUT) :: exp1
    INTEGER, INTENT(IN) :: sizeser, nconst, nvar, idp
    INTEGER, DIMENSION(:), ALLOCATABLE,  INTENT(INOUT) :: init
    TYPE(Refsettype), INTENT(INOUT) :: refset
    REAL(KIND = SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)),DIMENSION(:,:),ALLOCATABLE, INTENT(INOUT) :: oldbestx
    REAL(KIND = SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)),DIMENSION(:),ALLOCATABLE, INTENT(INOUT) :: fbest, &
                                                                                          oldfbest,xbest
    REAL(C_DOUBLE), INTENT(INOUT) :: starttime
    REAL(KIND = SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)),DIMENSION(:,:),ALLOCATABLE :: serializedata, serializedatawindow
    TYPE(Refsettype) :: bestsol, windowsol
    REAL(KIND = SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)),DIMENSION(:),ALLOCATABLE :: auxbestx
    REAL(KIND = SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)),DIMENSION(:),ALLOCATABLE ::  auxfbest, resultcomp
    INTEGER, DIMENSION(:), ALLOCATABLE :: refset_change
    INTEGER, DIMENSION(:), ALLOCATABLE :: indvect, indvect2
    INTEGER :: DIMEN(2), DIMEN2(2), send, rest, flagreturn, idsent, sent
    REAL(KIND = SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) ::cputime3,calctimeMPI


    ! NOTHING TO MIGRATE -- see asynchronous_slave_acess above. refset%f(1),
    ! refset%x(:,1) and refset%*(dim_refset) below are all reads past the end
    ! of a reference set of length zero.
    if (.NOT. ALLOCATED(refset%fpen)) RETURN
    if (size(refset%fpen) .LT. 1) RETURN

    CALL create_refset_empty ( bestsol, nvar, opts1, nconst, 1 )
    CALL create_refset_empty ( windowsol, nvar, opts1, nconst, 1 )
    ALLOCATE(serializedata(sizeser, 1))
    ALLOCATE(serializedatawindow(sizeser,1))
    ALLOCATE(auxbestx(nvar))
    ALLOCATE(auxfbest(1))


    ! check whether there is a new value, and receive it if there is
    CALL returnwindowvaluesdist(exp1, serializedatawindow, sizeser, flagreturn, idsent )
    if (flagreturn .EQ. 1) then
        CALL deserializerefset(windowsol, nvar, 1, serializedatawindow)
        cputime3 = calctimeMPI(exp1,starttime)
        CALL printreturnselectsolution(exp1, windowsol%fpen(1),oldfbest(1),cputime3, idsent)
        if (windowsol%fpen(1) .LT. oldfbest(1) ) then
          cputime3 = calctimeMPI(exp1,starttime)
          CALL printreplaceslavelog(exp1, windowsol%fpen(1), cputime3, opts1%globaloptions%dim_refset )
          CALL sort_refset(refset,opts1, indvect)
          refset_change = refset_change(indvect)
          refset%x(:,opts1%globaloptions%dim_refset) = windowsol%x(:,1)
          refset%f(opts1%globaloptions%dim_refset) = windowsol%f(1)
          refset%fpen(opts1%globaloptions%dim_refset) = windowsol%fpen(1)
          refset%penalty(opts1%globaloptions%dim_refset) = windowsol%penalty(1)
          if (nconst .GT. 0 ) then
            refset%nlc(:,opts1%globaloptions%dim_refset) =  windowsol%nlc(:,1)
          end if
          refset_change(opts1%globaloptions%dim_refset)=0
        end if
    end if

    CALL sort_refset(refset,opts1, indvect2)
    refset_change = refset_change(indvect2)
    send = 0
    ALLOCATE(resultcomp(1))

    ! Check whether there is data to send
    if (refset%f(1) .LT.  oldfbest(1) ) then
        cputime3 = calctimeMPI(exp1,starttime)
        ! ELEMENT 1, SPELLED OUT. resultcomp is ALLOCATE(resultcomp(1)) and
        ! refset%f has dim_refset elements, so the array form assigned an
        ! extent-dim_refset expression to an extent-1 array. Without bounds
        ! checking gfortran evaluates element 1 and nothing else -- which is
        ! what the code means, and why this has never been a live defect --
        ! but it ABORTS any bounds-checked build at the first migration:
        !     Array bound mismatch for dimension 1 of array 'refset' (8/1)
        ! seen with extents 8, 11, 6 and 5 in task 6.7. The comparison three
        ! lines above is already written on element 1, and so is every read
        ! of resultcomp below.
        resultcomp(1) = (( ( oldfbest(1) -  refset%f(1) )  /  oldfbest(1) ) * 100d0)
        CALL printcomparenewsolutionslavelog( exp1, auxfbest(1),oldfbest(1),resultcomp(1) , cputime3, resultcomp )

        if (resultcomp(1) .LT. 0.5d0 ) then
            send = 0
        else
            send = 1
            oldfbest(1) = refset%f(1)
            oldbestx(:,1) = refset%x(:,1)
        end if
    end if

    if (send .EQ. 1) then
        bestsol%x(:,1) = refset%x(:,1)
        bestsol%fpen(1) = refset%fpen(1)
        bestsol%f(1) = refset%f(1)
        bestsol%penalty(1) = refset%penalty(1)
        if (nconst .GT. 0 ) then
            bestsol%nlc(:,1) = refset%nlc(:,1)
        end if
        cputime3 = calctimeMPI(exp1,starttime)
        CALL serializerefset(bestsol, nvar, 1, serializedata, rest )
        CALL sendbestsolutiondist (exp1, serializedata, sizeser, init, sent)
        cputime3 = calctimeMPI(exp1,starttime)
        CALL printfinalsendslavelog( exp1 , bestsol%fpen(1) , cputime3)
    end if

    if (ALLOCATED(indvect) )  DEALLOCATE(indvect)
    if (ALLOCATED(indvect2) ) DEALLOCATE(indvect2)
    if (ALLOCATED(resultcomp)) DEALLOCATE(resultcomp)
    CALL destroy_refsettype(bestsol)
    CALL destroy_refsettype(windowsol)
    IF (ALLOCATED(auxfbest)) DEALLOCATE(auxfbest)
    IF (ALLOCATED(serializedatawindow) ) DEALLOCATE(serializedatawindow)
    IF (ALLOCATED(serializedata)) DEALLOCATE(serializedata)
    IF (ALLOCATED(auxbestx)) DEALLOCATE(auxbestx)


END SUBROUTINE




SUBROUTINE init_adapt_vars(exp1,adapt_master, NPROC, nvar, opts1, STATE)
    IMPLICIT NONE
    TYPE(C_PTR), INTENT(INOUT) :: exp1
    TYPE(adapt_vars), DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: adapt_master
    INTEGER, INTENT(IN) :: nvar
    INTEGER :: nvar3
    INTEGER :: nvar2, idb
    REAL(KIND = SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: nnn(2),nn(1),polim(3), dim
    INTEGER :: i, idp, dim_refset
    INTEGER, INTENT(IN) :: NPROC
    INTEGER :: rank_de
    TYPE(opts), INTENT(INOUT) :: opts1
    INTEGER, DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: STATE
 
    ALLOCATE(adapt_master(NPROC-1))

    rank_de = INT(NPROC/ 2d0)

    if (nvar .GT. 50) then
        nvar3=50
    else
        nvar3=nvar
    end if
 
    do i=1, NPROC-1
        idp = i-1
        if ( i .GE. 0  )  then
            
            if ( MOD(idp,20) .EQ. 0 )  then
                dim = 1
                adapt_master(i)%size_dim_de = nvar3 *1
                adapt_master(i)%de_f=0.9d0
                adapt_master(i)%de_cr=0.8d0
                adapt_master(i)%mt_str=2
                adapt_master(i)%ncounter_pen = 1
                adapt_master(i)%balance_pen = 0.0
            else if ( MOD(idp,20) .EQ. 1 )  then
                dim = 3
                adapt_master(i)%size_dim_de = nvar3 *2
                adapt_master(i)%de_f=0.7d0
                adapt_master(i)%de_cr=0.9d0
                adapt_master(i)%mt_str=1
                adapt_master(i)%ncounter_pen = 1000
                adapt_master(i)%balance_pen =  0.0
            else if ( MOD(idp,20) .EQ. 2 )  then
                dim = 5
                adapt_master(i)%size_dim_de = nvar3 *3
                adapt_master(i)%de_f=0.5d0
                adapt_master(i)%de_cr=0.9d0
                adapt_master(i)%mt_str=2
                adapt_master(i)%ncounter_pen = 10
                adapt_master(i)%balance_pen = 0.25
            else if ( MOD(idp,20) .EQ. 3 )  then
                dim = 10
                adapt_master(i)%size_dim_de = nvar3 *1
                adapt_master(i)%de_f=0.9d0
                adapt_master(i)%de_cr=0.9d0
                adapt_master(i)%mt_str=1
                adapt_master(i)%ncounter_pen = 20
                adapt_master(i)%balance_pen = 0.5
            else if ( MOD(idp,20) .EQ. 4 )  then
                dim = 15
                adapt_master(i)%size_dim_de = nvar3 *2
                adapt_master(i)%de_f=0.7d0
                adapt_master(i)%de_cr=0.7d0
                adapt_master(i)%mt_str=2
                adapt_master(i)%ncounter_pen = 100
                adapt_master(i)%balance_pen = 0.25
            else if ( MOD(idp,20) .EQ. 5 )  then
                dim = 12
                adapt_master(i)%size_dim_de = nvar3 *3
                adapt_master(i)%de_f=0.5d0
                adapt_master(i)%de_cr=0.7d0
                adapt_master(i)%mt_str=1
                adapt_master(i)%ncounter_pen = 1000
                adapt_master(i)%balance_pen = 0.25
            else if ( MOD(idp,20) .EQ. 6 )  then
                dim = 7.5
                adapt_master(i)%size_dim_de = nvar3 *1
                adapt_master(i)%de_f=0.9d0
                adapt_master(i)%de_cr=0.7d0
                adapt_master(i)%mt_str=2
                adapt_master(i)%ncounter_pen = 15
                adapt_master(i)%balance_pen = 0.25
            else if ( MOD(idp,20) .EQ. 7 )  then
                dim = 5
                adapt_master(i)%size_dim_de = nvar3 *2
                adapt_master(i)%de_f=0.7d0
                adapt_master(i)%de_cr=0.5d0
                adapt_master(i)%mt_str=1
                adapt_master(i)%ncounter_pen = 7
                adapt_master(i)%balance_pen = 0.25
            else if ( MOD(idp,20) .EQ. 8 )  then
                dim = 2
                adapt_master(i)%size_dim_de = nvar3 *3
                adapt_master(i)%de_f=0.5d0
                adapt_master(i)%de_cr=0.5d0
                adapt_master(i)%mt_str=2
                adapt_master(i)%ncounter_pen = 1000
                adapt_master(i)%balance_pen = 0.0
            else if ( MOD(idp,20) .EQ. 9 ) then
                dim = 0.5
                adapt_master(i)%size_dim_de = nvar3 *1
                adapt_master(i)%de_f=0.9d0
                adapt_master(i)%de_cr=0.5d0
                adapt_master(i)%mt_str=1
                adapt_master(i)%ncounter_pen = 1
                adapt_master(i)%balance_pen =  0.0
            else if ( MOD(idp,20) .EQ. 10 )  then
                dim = 1.5
                adapt_master(i)%size_dim_de = nvar3 *0.75
                adapt_master(i)%de_f=0.9d0
                adapt_master(i)%de_cr=0.8d0
                adapt_master(i)%mt_str=1
                adapt_master(i)%ncounter_pen = 1
                adapt_master(i)%balance_pen = 1.0
            else if ( MOD(idp,20) .EQ. 11 )  then
                dim = 3.5
                adapt_master(i)%size_dim_de = nvar3 *1.75
                adapt_master(i)%de_f=0.7d0
                adapt_master(i)%de_cr=0.9d0
                adapt_master(i)%mt_str=2
                adapt_master(i)%ncounter_pen = 4
                adapt_master(i)%balance_pen =  1.0
            else if ( MOD(idp,20) .EQ. 12 )  then
                dim = 5.5
                adapt_master(i)%size_dim_de = nvar3 *2.75
                adapt_master(i)%de_f=0.5d0
                adapt_master(i)%de_cr=0.9d0
                adapt_master(i)%mt_str=1
                adapt_master(i)%ncounter_pen = 10
                adapt_master(i)%balance_pen = 0.1
            else if ( MOD(idp,20) .EQ. 13 )  then
                dim = 10.5
                adapt_master(i)%size_dim_de = nvar3 *0.75
                adapt_master(i)%de_f=0.9d0
                adapt_master(i)%de_cr=0.9d0
                adapt_master(i)%mt_str=2
                adapt_master(i)%ncounter_pen = 20
                adapt_master(i)%balance_pen = 0.3
            else if ( MOD(idp,20) .EQ. 14 )  then
                dim = 15.5
                adapt_master(i)%size_dim_de = nvar3 *1.75
                adapt_master(i)%de_f=0.7d0
                adapt_master(i)%de_cr=0.7d0
                adapt_master(i)%mt_str=1
                adapt_master(i)%ncounter_pen = 1000
                adapt_master(i)%balance_pen = 0.3
            else if ( MOD(idp,20) .EQ. 15 )  then
                dim = 12.5
                adapt_master(i)%size_dim_de = nvar3 *2.75
                adapt_master(i)%de_f=0.5d0
                adapt_master(i)%de_cr=0.7d0
                adapt_master(i)%mt_str=2
                adapt_master(i)%ncounter_pen = 10
                adapt_master(i)%balance_pen = 0.2
            else if ( MOD(idp,20) .EQ. 16 )  then
                dim = 8
                adapt_master(i)%size_dim_de = nvar3 *0.75
                adapt_master(i)%de_f=0.9d0
                adapt_master(i)%de_cr=0.7d0
                adapt_master(i)%mt_str=1
                adapt_master(i)%ncounter_pen = 15
                adapt_master(i)%balance_pen = 0.75
            else if ( MOD(idp,20) .EQ. 17 )  then
                dim = 5.5
                adapt_master(i)%size_dim_de = nvar3 *1.75
                adapt_master(i)%de_f=0.7d0
                adapt_master(i)%de_cr=0.5d0
                adapt_master(i)%mt_str=2
                adapt_master(i)%ncounter_pen = 1000
                adapt_master(i)%balance_pen = 0.75
            else if ( MOD(idp,20) .EQ. 18 )  then
                dim = 2.2
                adapt_master(i)%size_dim_de = nvar3 *2.75
                adapt_master(i)%de_f=0.5d0
                adapt_master(i)%de_cr=0.5d0
                adapt_master(i)%mt_str=1
                adapt_master(i)%ncounter_pen = 2
                adapt_master(i)%balance_pen = 1.0
            else if ( MOD(idp,20) .EQ. 19 ) then
                dim = 1
                adapt_master(i)%size_dim_de = nvar3 *0.75
                adapt_master(i)%de_f=0.9d0
                adapt_master(i)%de_cr=0.5d0
                adapt_master(i)%mt_str=2
                adapt_master(i)%ncounter_pen = 1
                adapt_master(i)%balance_pen =  1.0
            end if
         else
                dim = 5d0
                adapt_master(i)%size_dim_de = nvar3 * 10
                adapt_master(i)%de_f= 0.9d0
                adapt_master(i)%de_cr=0.8d0
                adapt_master(i)%mt_str=1

                adapt_master(i)%ncounter_pen = 10
                adapt_master(i)%balance_pen = 0.5d0
         end if


         if ( adapt_master(i)%size_dim_de .LT. 5 ) adapt_master(i)%size_dim_de=5 

         CALL getbench(exp1,idb)

         if ( idb .EQ. 3 ) then
             nvar2= REAL(nvar,SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))/50d0
         else
             nvar2=nvar
         end if

         polim = (/  REAL(1.0d0,SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), &
                    REAL(-1.0d0,SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), &
           (-1d0) *dim * REAL( nvar2/1d0,KIND= SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) /)
         
         CALL SQUARE_ROOTS_POLINOM(polim, nnn)
         nn = maxval(nnn, MASK = nnn .GT. 0)
         dim_refset = CEILING(nn(1))
         if ( dim_refset .LT. 3 ) dim_refset=3 
         adapt_master(i)%size_dim_ess = dim_refset
         adapt_master(i)%pending = 0

        if ( i .LE. rank_de ) then
             adapt_master(i)%gsolver=2 ! DE
             STATE(i)=2
        else 
             adapt_master(i)%gsolver=1 ! eSS
             STATE(i)=1
        end if

    end do

    
END SUBROUTINE



SUBROUTINE adaptation_scores_master(exp1,adapt_master,adapt_master_origin,slaveScore,&
                                    counter_adapt_request,starttime,resultflag_adapt,&
                                    MAX_ADAPT,MAX_ADAPT_DE,MAX_ADAPT_ESS,idslave_to_adapt,&
                                    NPROC,slaveComm,STATE,LASTSENDADAPT)
        IMPLICIT NONE
        INTEGER, DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: STATE
        INTEGER, INTENT(INOUT) :: LASTSENDADAPT
        TYPE(C_PTR),  INTENT(INOUT) :: exp1
        TYPE(adapt_vars), DIMENSION(:), ALLOCATABLE, INTENT(INOUT)::adapt_master,adapt_master_origin
        REAL(KIND =SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)),DIMENSION(:),ALLOCATABLE,INTENT(INOUT) :: slaveComm, slaveScore
        INTEGER,DIMENSION(:),ALLOCATABLE, INTENT(INOUT) :: counter_adapt_request
        REAL(C_DOUBLE), INTENT(INOUT) :: starttime
        INTEGER, INTENT(INOUT) :: resultflag_adapt, idslave_to_adapt,MAX_ADAPT,MAX_ADAPT_DE,MAX_ADAPT_ESS, NPROC
               
        INTEGER :: bestid
        INTEGER,DIMENSION(:),ALLOCATABLE :: orderindexscore             
        REAL(KIND =SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)),DIMENSION(:),ALLOCATABLE ::slaveScore_aux          
        INTEGER :: counter_adapt, counter_adapt_ess, counter_adapt_de
        INTEGER :: i, accept, counter
        REAL(KIND = SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) ::calctimeMPI,cputime3
                
        ALLOCATE(orderindexscore(size(slaveScore)))
        ALLOCATE(slaveScore_aux(size(slaveScore)))
        slaveScore(idslave_to_adapt+1) = 0d0

        slaveScore_aux = slaveScore
        call QsortC_ind(slaveScore_aux, orderindexscore)
        bestid = orderindexscore(size(slaveScore))

        if ((counter_adapt_request(idslave_to_adapt+1) .EQ. 0)) then
            counter_adapt = 0
            counter_adapt_ess = 0
            counter_adapt_de = 0
            do i=1,NPROC-1
                if (counter_adapt_request(i) .NE. 0) then
                    counter_adapt = counter_adapt + 1
                    if (STATE(i) .EQ. 1) then
                        counter_adapt_ess = counter_adapt_ess + 1
                    end if
                    if (STATE(i) .EQ. 2) then
                        counter_adapt_de = counter_adapt_de + 1
                    end if
                end if
            end do

            if (( counter_adapt .LE. MAX_ADAPT) .AND. (slaveScore(bestid) .NE. 0)) then
                if ((adapt_master(idslave_to_adapt+1)%gsolver .EQ. 1) .AND. &
                                                (counter_adapt_ess .LT. MAX_ADAPT_ESS)) then                
                        accept = 1
                else if ((adapt_master(idslave_to_adapt+1)%gsolver .EQ. 2) .AND. &
                                                (counter_adapt_de  .LT. MAX_ADAPT_DE)) then 
                        accept = 1
                else   
                        accept = 0
                end if
            else
                accept = 0
            end if

            CALL adaptationsendmaster(exp1, idslave_to_adapt+1,adapt_master(bestid)%size_dim_ess, &
                adapt_master(bestid)%ncounter_pen,adapt_master(bestid)%balance_pen, accept,&
                adapt_master(bestid)%gsolver,adapt_master(bestid)%size_dim_de,adapt_master(bestid)%de_f,&
                adapt_master(bestid)%de_cr,adapt_master(bestid)%mt_str)

            if (accept .EQ. 1) then
              if (adapt_master(idslave_to_adapt+1)%gsolver .EQ. 1) then
                STATE(idslave_to_adapt+1)=1
              else if (adapt_master(idslave_to_adapt+1)%gsolver .EQ. 2) then
                STATE(idslave_to_adapt+1)=2
              endif
              CALL printadaptationscores(exp1, slaveScore, NPROC-1)
              counter_adapt_request(idslave_to_adapt+1) = 1
              slaveComm(idslave_to_adapt+1)  = 0d0
              adapt_master(idslave_to_adapt+1)%gsolver      =adapt_master(bestid)%gsolver
              adapt_master(idslave_to_adapt+1)%size_dim_de  =adapt_master(bestid)%size_dim_de
              
              adapt_master(idslave_to_adapt+1)%de_f         =adapt_master(bestid)%de_f
              adapt_master(idslave_to_adapt+1)%de_cr        =adapt_master(bestid)%de_cr
              adapt_master(idslave_to_adapt+1)%mt_str       =adapt_master(bestid)%mt_str
              adapt_master(idslave_to_adapt+1)%size_dim_ess =adapt_master(bestid)%size_dim_ess
              adapt_master(idslave_to_adapt+1)%ncounter_pen =adapt_master(bestid)%ncounter_pen
              adapt_master(idslave_to_adapt+1)%balance_pen  =adapt_master(bestid)%balance_pen
              cputime3 = calctimeMPI(exp1,starttime)
              CALL printadaptationmaster(exp1, idslave_to_adapt+1,bestid,adapt_master(bestid)%balance_pen, &
                    adapt_master(bestid)%size_dim_ess,adapt_master(bestid)%ncounter_pen,accept,resultflag_adapt, &
                    cputime3, adapt_master(bestid)%gsolver, adapt_master(bestid)%size_dim_de , adapt_master(bestid)%de_f , &
                    adapt_master(bestid)%de_cr, adapt_master(bestid)%mt_str )
            end if

        else
          accept = 1
          slaveComm(idslave_to_adapt+1)  = 0d0
          adapt_master(idslave_to_adapt+1)%gsolver      =adapt_master_origin(idslave_to_adapt+1)% gsolver
          adapt_master(idslave_to_adapt+1)%size_dim_de  =adapt_master_origin(idslave_to_adapt+1)% size_dim_de 
          adapt_master(idslave_to_adapt+1)%de_f         =adapt_master_origin(idslave_to_adapt+1)% de_f
          adapt_master(idslave_to_adapt+1)%de_cr        =adapt_master_origin(idslave_to_adapt+1)% de_cr
          adapt_master(idslave_to_adapt+1)%mt_str       =adapt_master_origin(idslave_to_adapt+1)% mt_str
          adapt_master(idslave_to_adapt+1)%size_dim_ess =adapt_master_origin(idslave_to_adapt+1)%size_dim_ess
          adapt_master(idslave_to_adapt+1)%ncounter_pen =adapt_master_origin(idslave_to_adapt+1)%ncounter_pen
          adapt_master(idslave_to_adapt+1)%balance_pen  =adapt_master_origin(idslave_to_adapt+1)%balance_pen

          CALL adaptationsendmaster(exp1, idslave_to_adapt+1,adapt_master(idslave_to_adapt+1)%size_dim_ess, &
                 adapt_master(idslave_to_adapt+1)%ncounter_pen,adapt_master(idslave_to_adapt+1)%balance_pen, accept,&
                 adapt_master(idslave_to_adapt+1)%gsolver,adapt_master(idslave_to_adapt+1)%size_dim_de,&
                 adapt_master(idslave_to_adapt+1)%de_f,adapt_master(idslave_to_adapt+1)%de_cr,&
                 adapt_master(idslave_to_adapt+1)%mt_str)

          counter_adapt_request(idslave_to_adapt+1) = 0
          cputime3 = calctimeMPI(exp1,starttime)
          CALL printdesadaptationmaster(exp1, idslave_to_adapt+1,idslave_to_adapt+1, &
                 adapt_master(idslave_to_adapt+1)%balance_pen, &
                 adapt_master(idslave_to_adapt+1)%size_dim_ess,&
                 adapt_master(idslave_to_adapt+1)%ncounter_pen,cputime3,&
                 adapt_master(idslave_to_adapt+1)%gsolver, adapt_master(idslave_to_adapt+1)%size_dim_de, &
                 adapt_master(idslave_to_adapt+1)%de_f , &
                 adapt_master(idslave_to_adapt+1)%de_cr, adapt_master(idslave_to_adapt+1)%mt_str )
        end if
        DEALLOCATE(orderindexscore)
        DEALLOCATE(slaveScore_aux)
                
END SUBROUTINE adaptation_scores_master

#endif

END MODULE parallelscattersearchfunctions

