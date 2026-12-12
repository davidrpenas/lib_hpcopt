MODULE common_functions
    USE scattersearchtypes

! Slots in the SHADE success-history memory (MF, MCR). eLSHADE+ fixes it at 5
! (eLSHADEplus_defaults.m:30) and so does every SHADE variant it descends from:
! one slot is written per generation, so a memory sized from NP (NP/10 was 208
! on B2) is never overwritten and CR/F keep being drawn from the 0.5 seed.
    INTEGER, PARAMETER :: SHADE_MEMORY_SIZE = 5

! Process exit code for the one failure class every CALL EXIT in this module
! reports: a routine was handed an array that is not ALLOCATED, i.e. its caller
! is broken and there is nothing to compute. All twenty of those sites used to
! pass a local INTEGER that was declared and never assigned, so the process left
! with an undefined code and a run that had aborted could report 0 -- a clean
! run, as far as whatever queued it could tell. 49 is the next free code after
! the ERROR[nn] validator exits and is documented next to them in
! include/error/def_errors.h (1-45 taken, 46 reserved for the NIST log_scale
! refusal, 47 fides.gn/fidesc.gn, 48 no evaluable point found).
    INTEGER, PARAMETER :: HPCOPT_EXIT_UNALLOCATED_ARRAY = 49

    INTEGER, PARAMETER :: SHADE_MIN_POPULATION = 4

! The smallest population the DE kernel of saCDE and hyper can mutate.
! combine_differential_evolution (scattersearchfunctions.f90) draws five
! donors, distinct from the member and from each other, whatever the strategy
! reads, so a population needs the member plus five. hete_param_DE2 floored the
! population at 5 and the slave adaptation's DE size is floored at 5 too: one
! short, and the donor draw then had no legal value and spun forever.
    INTEGER, PARAMETER :: DE_MIN_POPULATION = 6

    ! The five bound corrections a COSHADE worker can draw.
    INTEGER, PARAMETER :: BOUND_RULE_CLIP = 1, BOUND_RULE_REFLECT = 2, &
                          BOUND_RULE_RANDOM = 3, BOUND_RULE_WRAP = 4, BOUND_RULE_MIDPOINT = 5

! Clip and seed of the adaptive local-solver roulette, the "+" of eLSHADE+
! (eLSHADEplus.m:513-514 for the seed, :807-808 and :818-819 for the clip).
! The floor is what keeps an arm that stopped paying reachable, so it can
! recover; the cap is what keeps the skip branch a real option, so the local
! budget is never spent entirely on local searches.
    REAL(C_DOUBLE), PARAMETER :: SHADE_ROULETTE_W_MIN  = 0.1d0
    REAL(C_DOUBLE), PARAMETER :: SHADE_ROULETTE_W_MAX  = 0.9d0
    REAL(C_DOUBLE), PARAMETER :: SHADE_ROULETTE_W_INIT = 1.0d0 / 3.0d0

    CONTAINS
    
    
    
! ----------------------------------------------------------------------
! inicializa_Vector_Value
! ----------------------------------------------------------------------
    SUBROUTINE inicializa_Vector_Value(MM, D, Value)
	! argument declarations
        IMPLICIT NONE
        INTEGER, INTENT(IN):: D
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), INTENT(IN):: Value
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), INTENT(INOUT), POINTER:: MM                 
        ! local variable declarations
        INTEGER:: error
        ! Fortran statements
        ALLOCATE(MM(D), STAT=error)
        IF (error/=0) THEN
                PRINT *,"ERROR DE INICIALIZACION"
        END IF
        MM = Value
        PRINT *,"INIT"
        END SUBROUTINE inicializa_Vector_Value
        
           
     
        SUBROUTINE inicializa_Vector(MM, D)
        ! argument declarations
                IMPLICIT NONE;
                INTEGER, INTENT(IN):: D
                REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), INTENT(INOUT), ALLOCATABLE:: MM
        ! local variable declarations
                INTEGER:: error
        ! Fortran statements
                ALLOCATE(MM(D), STAT=error)
                IF (error/=0) THEN
                        PRINT *,"ERROR DE INICIALIZACION"
                END IF
        END SUBROUTINE inicializa_Vector        


! ----------------------------------------------------------------------
! destroy_Vector
! ----------------------------------------------------------------------
        SUBROUTINE destroy_Vector(MM)
        ! argument declarations
                IMPLICIT NONE;
                REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), INTENT(INOUT), ALLOCATABLE:: MM
        ! local variable declarations
                INTEGER:: error
        ! Fortran statements
                DEALLOCATE(MM, STAT=error)
                IF (error/=0) THEN
                        PRINT *,"ERROR EN LA DESTRUCCION"
                END IF
                !PRINT *,"DESTROY"
        END SUBROUTINE destroy_Vector


        SUBROUTINE slave_information(idp, dim_refset, ndiverse, MODE)
            IMPLICIT NONE
            INTEGER, INTENT(IN) :: idp, dim_refset, ndiverse, MODE
            
#ifdef MPI2
            CALL mpibarrieress()            
#endif
            if (idp .NE. 0) then
                WRITE(*, '(A10, I3, A20, I4, A15, I5)') "ID SLAVE: ", idp, &
                         "Refset size:", dim_refset , "ndiverse:", ndiverse
            end if
            
            if (MODE .EQ. 1) then
                if (idp .EQ. 0) then
                WRITE(*, '(A10, I3, A20, I4, A15, I5)') "ID SLAVE: ", idp, &
                         "Refset size:", dim_refset , "ndiverse:", ndiverse
                end if                
            end if
            
            
#ifdef MPI2
            CALL mpibarrieress()      
            ! To order the ouput messages
            ! CALL sleepmpi(1)
#endif              
        END SUBROUTINE slave_information
        
        
        
        SUBROUTINE optimization_begins(idp) 
            INTEGER, INTENT(INOUT) :: idp
            if (idp .EQ. 0 ) then
                print *, ""
                WRITE(*, '(A51)') "************ OPTIMIZATION BEGINS ******************"
                print *, ""
            end if
        END SUBROUTINE optimization_begins
        
        
        
! ----------------------------------------------------------------------
! evaluation_failed
! ----------------------------------------------------------------------
! THE definition of "this evaluation did not produce a usable cost".
!
! There were three of them, and they disagreed:
!
!   ssm_evalfc          value1 .NE. value1 .OR. ABS(value1) .GE. INF
!   shade / coshade     value1 .NE. value1 .OR. value1 .EQ. INF .OR. value1 .EQ. DBL_MAX
!   (the commented-out original of ssm_evalfc had DBL_MAX and lost it)
!
! so DBL_MAX was a failed evaluation for shade and a perfectly good cost for
! ssm_evalfc -- and DBL_MAX is exactly what the PEtab seam reports for a point
! AMICI cannot integrate (sigma <= 0 in v4.0.0) and what the AMIGO layer reports
! for a failed ODE solve. Through ssm_evalfc such a point entered the reference
! set with cost DBL_MAX, could seed a local search, and was not counted in
! EVALUATION FAILED.
!
! The three cases, and the one that is NOT a failure:
!   NaN        caught by x .NE. x. No comparison against a NAN constant can see
!              a NaN: under IEEE every comparison with a NaN is false, that one
!              included.
!   +/-inf     ABS covers the negative one, which `value1 .EQ. INF` let through.
!   DBL_MAX    ABS(x) .GE. HUGE(x) is true AT the sentinel, so the boundary is
!              closed. That is the whole point of this function.
!   1e300      finite, far below HUGE (1.797e308), and a legitimate cost for a
!              badly scaled least-squares objective. NOT a failure.
!
! HUGE(value1), not a setdblmax() call: the kind comes from the argument, so the
! predicate cannot drift from the type it is asked about, and it stays PURE.
        PURE LOGICAL FUNCTION evaluation_failed(value1)
            REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), INTENT(IN) :: value1

            evaluation_failed = (value1 .NE. value1) .OR. (ABS(value1) .GE. HUGE(value1))
        END FUNCTION evaluation_failed


! ----------------------------------------------------------------------
! run_has_no_evaluable_point
! ----------------------------------------------------------------------
! ONE decision, asked by the two places that end the process on a reference
! set of length zero: create_refset (scattersearchfunctions.f90) and
! adaptation_configuration (parallelscattersearchfunctions.f90). They were
! already drifting: create_refset had learnt about the budget latch and
! adaptation_configuration had not, so a latched slave with an empty reference
! set aborted the very job the other site had just decided to keep alive.
!
! An empty reference set has TWO innocent explanations, and the run survives
! it if EITHER holds:
!
!   the guard latched   the run-time budget ran out. Every evaluation from
!                       then on is refused by design and reported with the
!                       same non-evaluable sentinel, so an empty set says
!                       "this run is over", not "this model cannot be solved".
!   an evaluable        the run already has an answer. Ending it with "no
!   incumbent           evaluable point found" would be a lie: a cess restart
!                       whose fresh population all fails is not a run that
!                       computed nothing, and its incumbent is still the best
!                       point anybody found.
!
! Only when BOTH are absent has the run genuinely produced nothing. That is
! AMIGO B2 with AMIGO_MAXSTEPS=50: the integrator fails at every sampled
! point, no budget has run out, nothing was ever computed, and exit 48 is the
! truth about it.
!
! The incumbent of a run that has evaluated nothing is the INFINITE that
! initbestvars leaves in fbest, which evaluation_failed calls a failure -- so
! a caller with no incumbent to offer passes that, or passes nothing at all.
        LOGICAL FUNCTION run_has_no_evaluable_point(incumbent)
            IMPLICIT NONE
            REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), INTENT(IN) :: incumbent
            ! Why the run-time budget guard latched, if it has: 0 none,
            ! 1 evaluations, 2 time (BUDGET_LATCH_* in ls_budget.h).
            INTEGER(C_INT) :: lsbudgetlatchedwhy

            run_has_no_evaluable_point = .FALSE.
            ! Nested, not one .AND.: Fortran does not promise to stop at a
            ! false left operand and gfortran does not, so the C query would
            ! run on a latched guard too.
            if (lsbudgetlatchedwhy() .EQ. 0) then
                if (evaluation_failed(incumbent)) then
                    run_has_no_evaluable_point = .TRUE.
                end if
            end if
        END FUNCTION run_has_no_evaluable_point


! ----------------------------------------------------------------------
! budget_latched_stop
! ----------------------------------------------------------------------
! ONE answer to "has the run-time budget guard already ended this run, and
! under which criterion", shared by the sequential stopping test
! (check_stopping_criteria, scattersearchfunctions.f90) and by every
! cooperative one.
!
! The guard (budget_global_exhausted, ls_budget.c) LATCHES when the global
! budget is spent and from then on REFUSES every evaluation: nothing is
! computed, the point comes back as the non-evaluable sentinel, and the
! refusal is counted in a SEPARATE skipped counter -- never in nfuneval. So
! on a latched run no criterion that watches nfuneval can ever become true
! again: the counter it reads is frozen by construction.
!
! check_stopping_criteria learnt to ask the guard first and the cooperative
! paths did not, which is exactly how an evaluation-bounded saCeSS run
! stopped terminating: NFunEvals frozen one short of <maxevaluation>, the
! local solver answering 1.797e308 in 0 evaluations, and the global loop
! still turning at iteration 233 434. The six MPI methods stop through
! stoppingcriteriamodule / asynchronousstoppingcriteriaess (saCeSS, coshade,
! saCDE, hyper) or call the latter directly (aCeSS_dist, eSSm), and every
! one of those sites now asks this.
!
! reason carries the fin code of the criterion the guard actually hit, so a
! latched run ends exactly like the corresponding natural stop and the
! closing banner names the budget that ran out:
!
!   1 (BUDGET_LATCH_EVALS) -> fin 1, "maximum number of function evaluations"
!   2 (BUDGET_LATCH_TIME)  -> fin 2, "maximum computation time"
!
! reason is 0 when the guard has not latched, so a caller that copies it
! without looking at the result cannot invent a stop out of nothing.
        LOGICAL FUNCTION budget_latched_stop(reason)
            IMPLICIT NONE
            ! The fin code to report; 0 when there is nothing to report.
            INTEGER, INTENT(OUT) :: reason
            ! Why the run-time budget guard latched, if it has: 0 none,
            ! 1 evaluations, 2 time (BUDGET_LATCH_* in ls_budget.h).
            INTEGER(C_INT) :: lsbudgetlatchedwhy
            INTEGER :: why

            reason = 0
            budget_latched_stop = .FALSE.
            why = lsbudgetlatchedwhy()
            ! Asked in the same order as check_stopping_criteria asks it: the
            ! two latches are exclusive, but reading them the same way at both
            ! sites keeps them textually comparable, and the test asserts that
            ! the two sites agree.
            if (why .EQ. 2) then
                reason = 2
                budget_latched_stop = .TRUE.
            else if (why .EQ. 1) then
                reason = 1
                budget_latched_stop = .TRUE.
            end if
        END FUNCTION budget_latched_stop


        SUBROUTINE ending_solver_message(idp,fin,vtr_reached)
            INTEGER, INTENT(IN) :: idp
            INTEGER, INTENT(IN) :: fin
            ! fin == 3 is set both when the target is met and when a
            ! cooperating process signals that it has stopped. Without this the
            ! banner reported a target the run never reached.
            INTEGER, INTENT(IN) :: vtr_reached

            if (idp .EQ. 0) then
                print *, ""
                WRITE(*, '(A51)') "************ RESULTS ******************************"
                print *, ""
                
                   if (fin .eq. 1) then
                       WRITE(*, '(A67)') "[PROGRAM FINISHED] Maximum number of function evaluations achieved."
                   else if ( fin .eq. 2) then
                       WRITE(*, '(A55)') "[PROGRAM FINISHED] Maximum computation time achieved."                    
                   else if ( fin .eq. 3) then
                       if (vtr_reached .eq. 1) then
                       WRITE(*, '(A51)') "[PROGRAM FINISHED] Desired function value achieved."
                       else
                       WRITE(*, '(A65)') "[PROGRAM FINISHED] Stopped because a cooperating process finished."
                       end if
                   else if ( fin .eq. 4) then
                       WRITE(*, '(A52)') "[PROGRAM FINISHED] Optimization stopped by the user."
                   else if ( fin .eq. 5) then
                       WRITE(*, '(A80)') "[PROGRAM FINISHED] Maximum number of iterations without significant improvement."
                   end if
                print *, ""
            endif
            
            
        END SUBROUTINE ending_solver_message        
        
        
        
        SUBROUTINE seed_recount(exp1,id)
            INTEGER(C_INT) :: returnseedcounter, counterseed
            REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE :: seed
            INTEGER, INTENT(IN) :: id
            TYPE(C_PTR), INTENT(INOUT) :: exp1
                    
            counterseed = returnseedcounter(exp1)
            ALLOCATE( seed(counterseed))
            CALL returnseed(exp1, seed)
            WRITE(*, '(A2, I4, A25, F25.1)') 'ID' , id, ' -- SEED RANDOM NUMBERS:', seed(1)
            

            DEALLOCATE( seed)
        
        
        END SUBROUTINE seed_recount
! ----------------------------------------------------------------------
! print_Vector
! ----------------------------------------------------------------------
        SUBROUTINE print_Vector(MM)
        ! argument declarations
                IMPLICIT NONE;
                REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE:: MM
        ! local variable declarations
                INTEGER:: i
        ! Fortran statements
                DO i=1,size(MM,1)
                        PRINT *, MM(i)
                END DO
        END SUBROUTINE print_Vector
        

! ----------------------------------------------------------------------
! random_Vector_5
! ----------------------------------------------------------------------
    SUBROUTINE random_Vector_5(exp1, X, D, Xl, Xu, cont)
    ! argument declarations
        IMPLICIT NONE;
        TYPE(C_PTR), INTENT(INOUT) :: exp1
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE, INTENT(IN):: Xl, Xu
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE, INTENT(INOUT):: X
        INTEGER, INTENT(IN):: D, cont
        INTEGER :: i
    ! local variable declarations
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)):: random
        

        DO i=1,D
            random = RETURN_RANDOM_NUMBER(exp1)
            random = (random + REAL(cont,SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) ) / 5d0
            X(i) = (Xu(i)-Xl(i))*random+Xl(i)
        END DO

        
    END SUBROUTINE random_Vector_5
        
               

! ----------------------------------------------------------------------
! all_positive
! ----------------------------------------------------------------------
    SUBROUTINE all_positive(X)
    ! argument declarations
        IMPLICIT NONE;
                INTEGER :: i
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), INTENT(INOUT), ALLOCATABLE:: X


        DO i=1,size(X)
             if (X(i) < 0) then
                X(i) = REAL(-1.0,SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) * X(i)
             end if
        END DO

    END SUBROUTINE all_positive

! ----------------------------------------------------------------------
! random_Vector_SEED
! ----------------------------------------------------------------------
        SUBROUTINE random_Vector_SEED(exp1, X, D, Xl, Xu)
        ! argument declarations
                IMPLICIT NONE;
                INTEGER :: i
                TYPE(C_PTR), INTENT(INOUT) :: exp1
                REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE, INTENT(IN)::  Xl, Xu
                REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE, INTENT(INOUT):: X
                INTEGER, INTENT(IN):: D                 
        ! local variable declarations
                REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)):: random
                
                
                DO i=1,D                
                        random = RETURN_RANDOM_NUMBER(exp1)
                        X(i) = (Xu(i)-Xl(i))*random+Xl(i)
                END DO
        END SUBROUTINE random_Vector_SEED    
        
! ----------------------------------------------------------------------
! random_Vector_SEED_10
! ----------------------------------------------------------------------
        SUBROUTINE random_Vector_SEED_10(exp1,X,D)
        ! argument declarations
                IMPLICIT NONE;
                INTEGER :: i
                TYPE(C_PTR), INTENT(INOUT) :: exp1
                REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), INTENT(INOUT), ALLOCATABLE:: X        
                INTEGER, INTENT(IN) :: D
        ! local variable declarations
                REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)):: random
                
                
                DO i=1,D                
                        random = RETURN_RANDOM_NUMBER(exp1)
                        X(i) = REAL(random,SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))
                         
                END DO

        END SUBROUTINE random_Vector_SEED_10           
      
! ----------------------------------------------------------------------
! random_Matrix_SEED
! ----------------------------------------------------------------------
        SUBROUTINE random_Matrix_SEED_10(exp1,X,sizei,sizej)
        ! argument declarations
                IMPLICIT NONE
                INTEGER :: i,j
                TYPE(C_PTR), INTENT(INOUT) :: exp1
                REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:,:), INTENT(INOUT), ALLOCATABLE:: X
                INTEGER, INTENT(IN) :: sizei, sizej
        ! local variable declarations
                REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)):: random
                
                
                DO j=1,sizej        
                    DO i=1,sizei
                        random = RETURN_RANDOM_NUMBER(exp1)
                        X(i,j) = REAL(random,SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))
                    END DO
                END DO

        END SUBROUTINE random_Matrix_SEED_10   
               
        
! ----------------------------------------------------------------------
! RETURN_RANDOM_NUMBER
! ----------------------------------------------------------------------
        FUNCTION RETURN_RANDOM_NUMBER(exp1) RESULT (res)
            IMPLICIT NONE
            TYPE(C_PTR), INTENT(INOUT) :: exp1
            REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: getrngrandomserial,res
            
            res = REAL(getrngrandomserial(exp1),KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))
        
        END FUNCTION
        
! ----------------------------------------------------------------------
! RETURN_RANDOM_GAUSS
! ----------------------------------------------------------------------
        FUNCTION RETURN_RANDOM_GAUSS(exp1, mu, sigma) RESULT (res)
            IMPLICIT NONE
            TYPE(C_PTR), INTENT(INOUT) :: exp1
            REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), INTENT(INOUT) :: mu, sigma
            REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: rgauss, res
            
            res = REAL(rgauss(exp1, mu, sigma),KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))
        
        END FUNCTION

! ----------------------------------------------------------------------
! RETURN_RANDOM_CAUCHY
! ----------------------------------------------------------------------
        FUNCTION RETURN_RANDOM_CAUCHY(exp1, median, c_scale) RESULT (res)
            IMPLICIT NONE
            TYPE(C_PTR), INTENT(INOUT) :: exp1
            REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), INTENT(INOUT) :: median, c_scale
            REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: rcauchy, res

            res = REAL(rcauchy(exp1, median, c_scale),KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))

        END FUNCTION
! ----------------------------------------------------------------------
! griewank
! ----------------------------------------------------------------------
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) FUNCTION ex1 (X)
        ! argument declarations
                IMPLICIT NONE;
                REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), POINTER:: X
                
                ex1 = 4*x(1)*x(1)-2.1*x(1)**4+1/3*x(1)**6+x(1)*x(2)-4*x(2)*x(2)+4*x(2)**4;
                
        END FUNCTION ex1
        
        
! ----------------------------------------------------------------------
! INSERT_DINAMIC_VECTOR_DOUBLE_PRECISSION
! ----------------------------------------------------------------------
    SUBROUTINE INSERT_DINAMIC_VECTOR_DOUBLE_PRECISSION (X,currentsize)
            IMPLICIT NONE
            REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: X
            INTEGER, INTENT(IN) :: currentsize
            REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE :: X_temp
            
            ALLOCATE(X_temp(currentsize+1))
            X_temp(1:currentsize) = X
            !DEALLOCATE(X)
            CALL MOVE_ALLOC(X_temp,X)
            
    END SUBROUTINE INSERT_DINAMIC_VECTOR_DOUBLE_PRECISSION

! ----------------------------------------------------------------------
! FUSION_MATRIX
! ----------------------------------------------------------------------
    SUBROUTINE FUSION_MATRIX (matrix1,matrix2)
            IMPLICIT NONE
            REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:,:), ALLOCATABLE, INTENT(INOUT) :: matrix1
            REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:,:), ALLOCATABLE, INTENT(INOUT) :: matrix2
            REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:,:), ALLOCATABLE :: X_temp
            INTEGER :: DIM1(2), DIM2(2)

            DIM1 = shape(matrix1)
            DIM2 = shape(matrix2)

            ALLOCATE(X_temp(DIM1(1), DIM1(2)+DIM2(2)))
            X_temp(:,1:DIM1(2)) = matrix1
            X_temp(:,DIM1(2)+1:DIM1(2)+DIM2(2)) = matrix2

            CALL MOVE_ALLOC(X_temp,matrix2)

    END SUBROUTINE FUSION_MATRIX

! ----------------------------------------------------------------------
! FUSION_VECTOR
! ----------------------------------------------------------------------
    SUBROUTINE FUSION_VECTOR (vector1,vector2)
            IMPLICIT NONE
            REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE, INTENT(IN) :: vector1
            REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: vector2
            REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE :: X_temp
            INTEGER :: DIM1, DIM2

            DIM1 = size(vector1)
            DIM2 = size(vector2)

            ALLOCATE(X_temp(DIM1+DIM2))
            X_temp(1:DIM1) = vector1
            X_temp(DIM1+1:DIM1+DIM2) = vector2

            CALL MOVE_ALLOC(X_temp,vector2)

    END SUBROUTINE FUSION_VECTOR
    
! ----------------------------------------------------------------------
! FUSION_VECTOR_INT
! ----------------------------------------------------------------------
    SUBROUTINE FUSION_VECTOR_INT (vector1,vector2)
            IMPLICIT NONE
            INTEGER, DIMENSION(:), ALLOCATABLE, INTENT(IN) :: vector1
            INTEGER, DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: vector2
            INTEGER, DIMENSION(:), ALLOCATABLE :: X_temp
            INTEGER :: DIM1, DIM2

            DIM1 = size(vector1)
            DIM2 = size(vector2)

            ALLOCATE(X_temp(DIM1+DIM2))
            X_temp(1:DIM1) = vector1
            X_temp(DIM1+1:DIM1+DIM2) = vector2

            CALL MOVE_ALLOC(X_temp,vector2)

    END SUBROUTINE FUSION_VECTOR_INT    

! ----------------------------------------------------------------------
! PRINT_MATRIX
! ----------------------------------------------------------------------
    SUBROUTINE PRINT_MATRIX (matrix)
            IMPLICIT NONE
            REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:,:), ALLOCATABLE, INTENT(IN) :: matrix
            INTEGER :: DIMEN(2), i,j

            DIMEN = shape(matrix)
            do, j=1,DIMEN(2)
                write(*, *) ( matrix(i,j), i=1,DIMEN(1))
            enddo
    END SUBROUTINE PRINT_MATRIX
    
! ----------------------------------------------------------------------
! PRINT_MATRIX_INTEGER
! ----------------------------------------------------------------------
    SUBROUTINE PRINT_MATRIX_INTEGER (matrix)
            IMPLICIT NONE
            INTEGER, DIMENSION(:,:), ALLOCATABLE, INTENT(IN) :: matrix
            INTEGER :: DIMEN(2), i,j

            DIMEN = shape(matrix)
            do, j=1,DIMEN(2)
                write(*, *) ( matrix(i,j), i=1,DIMEN(1))
            enddo
    END SUBROUTINE PRINT_MATRIX_INTEGER

! ----------------------------------------------------------------------
! SQUARE_ROOTS_POLINOM
! ----------------------------------------------------------------------
    SUBROUTINE SQUARE_ROOTS_POLINOM (matrix1, result1)
        REAL(SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(3), INTENT(IN) :: matrix1
        REAL(SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(2), INTENT(INOUT) :: result1

        result1(1) = (-matrix1(2) + SQRT((matrix1(2)** REAL(2.0,SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) )&
        -4.0*matrix1(1)*matrix1(3))) / &
                REAL(2.0,SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) *matrix1(1)
        result1(2) = (-matrix1(2) - SQRT((matrix1(2)** REAL(2.0,SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) )&
        -4.0*matrix1(1)*matrix1(3))) / &
                REAL(2.0,SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) *matrix1(1)
    END SUBROUTINE SQUARE_ROOTS_POLINOM


! ----------------------------------------------------------------------
! choose
! ----------------------------------------------------------------------    
    function choose(vector) result (res)

        IMPLICIT NONE
        INTEGER, DIMENSION(:), ALLOCATABLE, INTENT(IN) :: vector
        INTEGER, DIMENSION(:), ALLOCATABLE :: vectint
        INTEGER :: res, i, j, contador

        ALLOCATE(vectint(size(vector)))

        contador = 0
        vectint = vectint * 0
        do j = 1, size(vector)
            vectint(j) = j
            do i = 1, size(vector)
                if (findinteger(vectint, i) .eq. 0) then
                    contador = contador + 1
                end if
            end do
        end do
        
        res = contador

        DEALLOCATE(vectint)

    end function choose

! ----------------------------------------------------------------------
! findinteger
! ----------------------------------------------------------------------
    function findinteger(vector,value1) result (res)
        IMPLICIT NONE
        INTEGER, DIMENSION(:), ALLOCATABLE,  INTENT(IN) :: vector
        INTEGER, INTENT(IN) :: value1
        INTEGER :: i, res

        if (ALLOCATED(vector)) then
            res = 0
            do i = 1, size(vector)
                if (vector(i) .eq. value1) then
                    res = 1
                end if
            end do
        else
            print *, "ERROR : array not allocated in findinteger"
            CALL EXIT(HPCOPT_EXIT_UNALLOCATED_ARRAY)
        end if
    end function

! ----------------------------------------------------------------------
! find_in_vector
! ----------------------------------------------------------------------
    SUBROUTINE find_in_vector(vector,value1,vectorout,opt)
        IMPLICIT NONE
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE,  INTENT(IN) :: vector
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), INTENT(IN) :: value1
        INTEGER, DIMENSION(:), ALLOCATABLE,  INTENT(INOUT) :: vectorout
        INTEGER, DIMENSION(:), ALLOCATABLE :: temp
        character(len=2), intent(in)  :: opt
        INTEGER :: i, contador, empty

        if (ALLOCATED(vector)) then
            if (.not.ALLOCATED(vectorout)) ALLOCATE(vectorout(size(vector)))
            vectorout = vectorout * 0
            contador = 1
            empty = 0
            do i = 1, size(vector)
                if (opt .eq. "EQ") then
                    if (vector(i) .eq. value1) then
                        vectorout(contador) = i
                        contador = contador + 1
                        empty = 1
                    end if
                else if (opt .eq. "LT") then
                    if (vector(i) .lt. value1) then
                    vectorout(contador) = i
                    contador = contador + 1
                    empty = 1
                    end if
                else if (opt .eq. "GT") then
                    if (vector(i) .gt. value1) then
                    vectorout(contador) = i
                    contador = contador + 1
                    empty = 1
                    end if
                else if (opt .eq. "GE") then
                    if (vector(i) .ge. value1) then
                    vectorout(contador) = i
                    contador = contador + 1
                    empty = 1
                    end if                    
                end if
            end do
            if (empty .EQ. 1) then
                ALLOCATE(temp(contador-1))
                temp = vectorout(1:contador-1)
                CALL MOVE_ALLOC(temp, vectorout)
            else
                DEALLOCATE(vectorout)
            end if
        else
            print *, "ERROR : array not allocated in find_in_vector"
            CALL EXIT(HPCOPT_EXIT_UNALLOCATED_ARRAY)
        end if

    END SUBROUTINE find_in_vector
    
    
! ----------------------------------------------------------------------
! find_in_vector_int
! ----------------------------------------------------------------------
    SUBROUTINE find_in_vector_int(vector,value1,vectorout,opt)
        IMPLICIT NONE
        INTEGER, DIMENSION(:), ALLOCATABLE,  INTENT(IN) :: vector
        INTEGER, INTENT(IN) :: value1
        INTEGER, DIMENSION(:), ALLOCATABLE,  INTENT(INOUT) :: vectorout
        INTEGER, DIMENSION(:), ALLOCATABLE :: temp
        character(len=2), intent(in)  :: opt
        INTEGER :: i, contador, empty

        if (ALLOCATED(vector)) then
            if (.not.ALLOCATED(vectorout)) ALLOCATE(vectorout(size(vector)))
            vectorout = vectorout * 0
            contador = 1
            empty = 0
            do i = 1, size(vector)
                if (opt .eq. "EQ") then
                    if (vector(i) .eq. value1) then
                        vectorout(contador) = i
                        contador = contador + 1
                        empty = 1
                    end if
                else if (opt .eq. "LT") then
                    if (vector(i) .LT. value1) then
                    vectorout(contador) = i
                    contador = contador + 1
                    empty = 1
                    end if
                else if (opt .eq. "GT") then
                    if (vector(i) .GT. value1) then
                    vectorout(contador) = i
                    contador = contador + 1
                    empty = 1
                    end if
                else if (opt .eq. "GE") then
                    if (vector(i) .GE. value1) then
                    vectorout(contador) = i
                    contador = contador + 1
                    empty = 1
                    end if                    
                end if
            end do
            if (empty .EQ. 1) then
                ALLOCATE(temp(contador-1))
                temp = vectorout(1:contador-1)
                CALL MOVE_ALLOC(temp, vectorout)
            else
                DEALLOCATE(vectorout)
            end if
        else
            print *, "ERROR : array not allocated in find_in_vector_int"
            CALL EXIT(HPCOPT_EXIT_UNALLOCATED_ARRAY)
        end if

    END SUBROUTINE find_in_vector_int
        
    
! ----------------------------------------------------------------------
! replace_zeros
! ----------------------------------------------------------------------
    SUBROUTINE replace_matrix(matrix,value1)
        IMPLICIT NONE
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:,:), ALLOCATABLE,  INTENT(INOUT) :: matrix
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), INTENT(IN)  :: value1
        INTEGER :: i,j, DIMEN(2)

        if (ALLOCATED(matrix)) then
            DIMEN = shape(matrix)

            do j = 1, DIMEN(2)
                do i = 1, DIMEN(1)
                    if (matrix(i, j) .eq. REAL(0.0, KIND = SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))) then
                        matrix(i, j) = REAL(value1, KIND = SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))
                    end if
                end do
            end do

        else
            print *, "ERROR : array not allocated in replace_matrix"
            CALL EXIT(HPCOPT_EXIT_UNALLOCATED_ARRAY)
        end if
        

    END SUBROUTINE replace_matrix    

! ----------------------------------------------------------------------
! nchoosek_fpar
! ----------------------------------------------------------------------
    SUBROUTINE nchoosek_fpar (vector, pars, vectorout)
        IMPLICIT NONE
        INTEGER, DIMENSION(:), ALLOCATABLE,  INTENT(IN) :: vector
        INTEGER, INTENT(IN) :: pars
        INTEGER, DIMENSION(:,:), ALLOCATABLE, INTENT(INOUT) :: vectorout
        INTEGER, DIMENSION(:), ALLOCATABLE :: vectint
        INTEGER :: sizer, i, j, contador

        if (ALLOCATED(vector)) then
            
            sizer = choose(vector)
            ALLOCATE(vectorout(sizer,pars))
            ALLOCATE(vectint(size(vector)))

            contador = 1
            vectint = vectint * 0
            do j = 1, size(vector)
                vectint(j) = j
                do i = 1, size(vector)
                    if (findinteger(vectint, i) .eq. 0) then
                        vectorout(contador,1) = vector(j)
                        vectorout(contador,2) = vector(i)
                        contador = contador + 1
                    end if
                end do
            end do

            DEALLOCATE(vectint)

        else
            print *, "ERROR : array not allocated in nchoosek_fpar"
            CALL EXIT(HPCOPT_EXIT_UNALLOCATED_ARRAY)
        end if
        
    END SUBROUTINE nchoosek_fpar

! ----------------------------------------------------------------------
! DELETE_VALUES_VECTOR_INT
! ----------------------------------------------------------------------
    SUBROUTINE delete_values_vector_INT (vector1,num)
        IMPLICIT NONE
        INTEGER, DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: vector1
        INTEGER, DIMENSION(:), ALLOCATABLE :: temp
        INTEGER, INTENT(IN) :: num

        if (ALLOCATED(vector1)) then
            ALLOCATE(temp(size(vector1) - num))
            temp = vector1(num + 1:size(vector1))
            CALL MOVE_ALLOC(temp, vector1)
        else
            print *, "ERROR : array not allocated in delete_values_vector_INT"
            CALL EXIT(HPCOPT_EXIT_UNALLOCATED_ARRAY)
        end if

    END SUBROUTINE delete_values_vector_INT

! ----------------------------------------------------------------------
! RANDPERM_INT
! ----------------------------------------------------------------------
    SUBROUTINE randperm_int (exp1, vector1)
        IMPLICIT NONE
        TYPE(C_PTR), INTENT(INOUT) :: exp1
        INTEGER, DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: vector1
        INTEGER :: i,valor, exit1
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: random

        if (ALLOCATED(vector1))then
            
            vector1 = 0 * vector1
            
            
            do i = 1, size(vector1)
                exit1 = 0
                do while (exit1 .eq. 0)
                    !CALL RANDOM_NUMBER(random)
                    random = RETURN_RANDOM_NUMBER(exp1)
                    valor = MOD(CEILING(random*(size(vector1)+1)), size(vector1)+1)
                    if (findinteger(vector1, valor) .eq. 0) then
                        vector1(i) = valor
                        exit1 = 1
                    end if
                end do
            end do
            
        else
            print *, "ERROR : array not allocated in randperm_int"
            CALL EXIT(HPCOPT_EXIT_UNALLOCATED_ARRAY)
        end if

    END SUBROUTINE randperm_int



! ----------------------------------------------------------------------
! VARIANCE_VECTOR
! ----------------------------------------------------------------------
    FUNCTION variance_vector (vector1) result(variance)
        IMPLICIT NONE
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE, INTENT(IN) :: vector1
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: variance, avg

        if (ALLOCATED(vector1)) then
            ! A ZERO-LENGTH VECTOR IS NOT AN ERROR, AND ITS VARIANCE IS NOT 0/0.
            ! The "Initial Pop:" line of coshade, hyper, sacde and sacess prints
            ! variance_vector(pop%refset%fpen), and a slave whose budget guard
            ! has latched reaches that print with an ALLOCATED reference set of
            ! length zero -- create_refset decides that on purpose, it is not a
            ! failure. Both expressions below are then 0/0, and the line reported
            ! NaN for a run that is behaving exactly as designed. Nothing is the
            ! variance of nothing: report 0.
            if (size(vector1) .LT. 1) then
                variance = 0.0d0
            else
                avg = REAL(SUM(vector1)/size(vector1), KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))
                variance = SUM((vector1 - avg)**2)/size(vector1)
            end if
        else
            print *, "ERROR : array not allocated in variance_vector"
            CALL EXIT(HPCOPT_EXIT_UNALLOCATED_ARRAY)
        end if        
        
    END FUNCTION variance_vector
    
    
! ----------------------------------------------------------------------
! abs_matrix
! ----------------------------------------------------------------------
    FUNCTION abs_matrix (vector1) result(res)
        IMPLICIT NONE
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:,:), ALLOCATABLE, INTENT(IN) :: vector1
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:,:), ALLOCATABLE :: res
        INTEGER :: i,j, DIMEN(2)
        
        if (ALLOCATED(vector1)) then
            DIMEN = shape(vector1)
            ALLOCATE(res(DIMEN(1), DIMEN(2)))
            i = 1
            j = 1
            res = reshape((/ ((abs(vector1(i, j)), i = 1, DIMEN(1)), j = 1, DIMEN(2)) /), (/ DIMEN(1), DIMEN(2) /))
        else
            print *, "ERROR : array not allocated in abs_matrix"
            CALL EXIT(HPCOPT_EXIT_UNALLOCATED_ARRAY)
        end if
        
    END FUNCTION abs_matrix    
    
! ----------------------------------------------------------------------
! MAX_MATRIX
! ----------------------------------------------------------------------
    FUNCTION max_matrix (matrix1,matrix2) result(res)
        IMPLICIT NONE
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:,:), ALLOCATABLE, INTENT(IN) :: matrix1, matrix2
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:,:), ALLOCATABLE :: res
        INTEGER :: i,j, DIMEN(2)
        
        DIMEN = shape(matrix1)
        ALLOCATE(res(DIMEN(1),DIMEN(2)))
        
        if (ALLOCATED(matrix1) .and. ALLOCATED(matrix2)) then
            do j = 1, DIMEN(2)
                do i = 1, DIMEN(1)
                    if (matrix1(i, j) .GE. matrix2(i, j)) then
                        res(i, j) = matrix1(i, j)
                    else
                        res(i, j) = matrix2(i, j)
                    end if
                end do
            end do

        else
            print *, "ERROR : array not allocated in max_matrix"
            CALL EXIT(HPCOPT_EXIT_UNALLOCATED_ARRAY)
        end if
              
        
    END FUNCTION max_matrix      
    
! ----------------------------------------------------------------------
! compare_vector
! ----------------------------------------------------------------------
    FUNCTION compare_vector (vector1,value1,opt, sizer) result(res1)
        IMPLICIT NONE
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE, INTENT(IN) :: vector1
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), INTENT(IN) :: value1
        INTEGER, INTENT(INOUT) :: sizer
        character(len=2), intent(in)  :: opt
        
        INTEGER, DIMENSION(:), ALLOCATABLE :: res1
        INTEGER :: i
        
        if (ALLOCATED(vector1)) then
            ALLOCATE(res1(size(vector1)))
            res1 = res1 * 0
            sizer = 0
            do i = 1, size(vector1)
                if (opt .eq. "LT") then
                    if (vector1(i) .LT. value1) then
                        res1(i) = 1
                        sizer = sizer + 1
                    end if
                else if (opt .eq. "GT") then
                    if (vector1(i) .GT. value1) then
                    res1(i) = 1
                    sizer = sizer + 1
                    end if
                else if (opt .eq. "EQ") then
                    res1(i) = 1
                    sizer = sizer + 1
                end if
            end do
            
            !if (sizer .eq. 0 ) DEALLOCATE(res1)
        else
            print *, "ERROR : array not allocated in compare_vector"
            CALL EXIT(HPCOPT_EXIT_UNALLOCATED_ARRAY)
        end if
      
    END FUNCTION compare_vector   
    
! ----------------------------------------------------------------------
! compare_matrix
! ----------------------------------------------------------------------
    FUNCTION compare_matrix (matrix1,value1,opt) result(res1)
        IMPLICIT NONE
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:,:), ALLOCATABLE, INTENT(IN) :: matrix1
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), INTENT(IN) :: value1
        character(len=2), intent(in)  :: opt
        
        INTEGER, DIMENSION(:,:), ALLOCATABLE :: res1
        INTEGER :: i,j, DIMEN(2), size
        
        
        if (ALLOCATED(matrix1)) then
            DIMEN = shape(matrix1)
            ALLOCATE(res1(DIMEN(1), DIMEN(2)))
            res1 = res1 * 0
            size = 0
            do j = 1, DIMEN(2)
                do i = 1, DIMEN(1)
                    if (opt .eq. "LT") then
                        if (matrix1(i, j) .LT. value1) then
                            res1(i, j) = 1
                            size = size + 1
                        end if
                    else if (opt .eq. "GT") then
                        if (matrix1(i, j) .GT. value1) then
                            res1(i, j) = 1
                            size = size + 1
                        end if
                    else if (opt .eq. "EQ") then
                        if (matrix1(i, j) .EQ. value1) then
                            res1(i, j) = 1
                            size = size + 1
                        end if
                    end if
                end do
            end do
            
            !if ( size .eq. 0 ) DEALLOCATE(res1)
            
        else
            print *, "ERROR : array not allocated in compare_matrix"
            CALL EXIT(HPCOPT_EXIT_UNALLOCATED_ARRAY)
        end if
      
    END FUNCTION compare_matrix     

! ----------------------------------------------------------------------
! compare_multiple_matrix
! ----------------------------------------------------------------------
    FUNCTION compare_multiple_matrix (matrix1,matrix2, size, opt) result(res1)
        IMPLICIT NONE
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:,:), ALLOCATABLE, INTENT(IN) :: matrix1, matrix2
        INTEGER, INTENT(INOUT) :: size
        character(len=2), intent(in)  :: opt
        INTEGER, DIMENSION(:,:), ALLOCATABLE :: res1
        INTEGER :: i,j, DIMEN(2)
        
        
            
        if (ALLOCATED(matrix1) .and. ALLOCATED(matrix2)) then
            DIMEN = shape(matrix1)
            ALLOCATE(res1(DIMEN(1), DIMEN(2)))
            res1 = res1 * 0        
            size = 0
            do j = 1, DIMEN(2)
                do i = 1, DIMEN(1)
                    if (opt .eq. "LT") then
                        if (matrix1(i, j) .LT. matrix2(i, j)) then
                            res1(i, j) = 1
                            size = size + 1
                        end if
                    else if (opt .eq. "GT") then
                        if (matrix1(i, j) .GT. matrix2(i, j)) then
                        res1(i, j) = 1
                        size = size + 1
                        end if
                    else if (opt .eq. "EQ") then
                        if (matrix1(i, j) .EQ. matrix2(i, j)) then
                            res1(i, j) = 1
                            size = size + 1
                        end if
                    else if (opt .eq. "NE") then
                        if (matrix1(i, j) .NE. matrix2(i, j)) then
                            res1(i, j) = 1
                            size = size + 1
                        end if
                    end if                    
                end do
                
            end do
            
            !if ( size .eq. 0 ) DEALLOCATE(res1)
        else
            print *, "ERROR : array not allocated in compare_multiple_vector"
            CALL EXIT(HPCOPT_EXIT_UNALLOCATED_ARRAY)
        end if
      
    END FUNCTION compare_multiple_matrix     
    
    
    
    
! ----------------------------------------------------------------------
! compare_multiple_matrix
! ----------------------------------------------------------------------
    FUNCTION compare_multiple_matrix_int (matrix1,matrix2, size, opt) result(res1)
        IMPLICIT NONE
        INTEGER, DIMENSION(:,:), ALLOCATABLE, INTENT(INOUT) :: matrix1, matrix2
        INTEGER, INTENT(INOUT) :: size
        character(len=2), intent(in)  :: opt
        INTEGER, DIMENSION(:,:), ALLOCATABLE :: res1
        INTEGER :: i,j, DIMEN(2)
        
        
            
        if (ALLOCATED(matrix1) .and. ALLOCATED(matrix2)) then
            DIMEN = shape(matrix1)
            ALLOCATE(res1(DIMEN(1), DIMEN(2)))
            res1 = 0        
            size = 0
            do j = 1, DIMEN(2)
                do i = 1, DIMEN(1)
                    if (opt .eq. "LT") then
                        if (matrix1(i, j) .LT. matrix2(i, j)) then
                            res1(i, j) = 1
                            size = size + 1
                        end if
                    else if (opt .eq. "GT") then
                        if (matrix1(i, j) .GT. matrix2(i, j)) then
                        res1(i, j) = 1
                        size = size + 1
                        end if
                    else if (opt .eq. "EQ") then
                        if (matrix1(i, j) .EQ. matrix2(i, j)) then
                            res1(i, j) = 1
                            size = size + 1
                        end if
                    else if (opt .eq. "EB") then
                        if ((matrix1(i, j) .EQ. matrix2(i, j)) .AND. (matrix1(i, j) .EQ. 1) ) then
                            res1(i, j) = 1
                            size = size + 1
                        end if  
                    else if (opt .eq. "NE") then
                        if (matrix1(i, j) .NE. matrix2(i, j)) then
                            res1(i, j) = 1
                            size = size + 1
                        end if
                    end if                    
                end do
                
            end do
            
            !if ( size .eq. 0 ) DEALLOCATE(res1)
        else
            print *, "ERROR : array not allocated in compare_multiple_vector"
            CALL EXIT(HPCOPT_EXIT_UNALLOCATED_ARRAY)
        end if
      
    END FUNCTION compare_multiple_matrix_int    
        
    
! ----------------------------------------------------------------------

! ----------------------------------------------------------------------
! compare_multiple_vector
! ----------------------------------------------------------------------
    FUNCTION compare_multiple_vector(vector1, vector2, sizer, opt) result(res1)
        IMPLICIT NONE
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE, INTENT(IN) :: vector1, vector2
        INTEGER, INTENT(INOUT) :: sizer
        character(len = 2), intent(in) :: opt

        INTEGER, DIMENSION(:), ALLOCATABLE :: res1
        INTEGER :: i

        ALLOCATE(res1(size(vector1)))
        res1 = res1 * 0
        if (ALLOCATED(vector1) .and. ALLOCATED(vector2)) then
            sizer = 0
            do i = 1, size(vector1)
                if (opt .eq. "LT") then
                    if (vector1(i) .LT. vector2(i)) then
                        res1(i) = 1
                        sizer = sizer + 1
                    end if
                else if (opt .eq. "GT") then
                    if (vector1(i) .GT. vector2(i)) then
                    res1(i) = 1
                    sizer = sizer + 1
                    end if
                else if (opt .eq. "EQ") then
                    if (vector1(i) .EQ. vector2(i)) then
                    res1(i) = 1
                    sizer = sizer + 1
                    end if
                end if
            end do
            
            !if (sizer .eq. 0 ) DEALLOCATE(res1)
        else
            print *, "ERROR : array not allocated in compare_multiple_vector"
            CALL EXIT(HPCOPT_EXIT_UNALLOCATED_ARRAY)
        end if

    END FUNCTION compare_multiple_vector

! ----------------------------------------------------------------------
! row_one
! ----------------------------------------------------------------------
    SUBROUTINE row_one (res1,res2,sizer)
        IMPLICIT NONE
        INTEGER, DIMENSION(:,:), ALLOCATABLE, INTENT(IN) :: res1
        INTEGER, DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: res2
        INTEGER, INTENT(INOUT) :: sizer
        
        INTEGER :: i,j, DIMEN(2), cont

        if (ALLOCATED(res1) .and. ALLOCATED(res2)) then
            DIMEN = shape(res1)
            res2 = res2 * 0
            sizer = 0
            do j = 1, DIMEN(2)
                cont = 0
                do i = 1, DIMEN(1)
                    if (res1(i, j) .eq. 1) then
                        cont = cont + 1
                    end if
                end do

                if (cont .eq. DIMEN(1)) then
                    res2(j) = 1
                    sizer = sizer + 1
                end if
            end do
        else
            print *, "ERROR : array not allocated in row_one"
            CALL EXIT(HPCOPT_EXIT_UNALLOCATED_ARRAY)
        end if
      
    END SUBROUTINE row_one    
        
! ----------------------------------------------------------------------
! index_of_ones
! ----------------------------------------------------------------------
    SUBROUTINE index_of_ones (res1,BBB)
        IMPLICIT NONE
        INTEGER, DIMENSION(:), ALLOCATABLE, INTENT(IN) :: res1
        INTEGER, DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: BBB
        INTEGER :: i, cont
        
        
        if (ALLOCATED(res1)) then
            BBB = BBB * 0
            cont = 1
            do i = 1, size(res1)
                if (res1(i) .eq. 1) then
                    BBB(cont) = i
                    cont = cont + 1
                end if
            end do
        else
            print *, "ERROR : array not allocated in index_of_ones"
            CALL EXIT(HPCOPT_EXIT_UNALLOCATED_ARRAY)
        end if
      
    END SUBROUTINE index_of_ones
    
! ----------------------------------------------------------------------
! reajust_index
! ----------------------------------------------------------------------
    SUBROUTINE reajust_index (res1)
        IMPLICIT NONE
        INTEGER, DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: res1
        INTEGER, DIMENSION(:), ALLOCATABLE :: outv
        INTEGER :: i , sizer
        
        if (ALLOCATED(res1)) then
            sizer = 0
            do i = 1, size(res1)
                if (res1(i) > 0) then
                    sizer = sizer + 1
                end if
            end do

            if (sizer > 0) then
                ALLOCATE(outv(sizer))
                outv = res1(1:sizer)
                DEALLOCATE(res1)
                ALLOCATE(res1(sizer))
                CALL MOVE_ALLOC(outv,res1)
            else 
                DEALLOCATE(res1)
            end if
        else
            print *, "ERROR : array not allocated in reajust_index"
            CALL EXIT(HPCOPT_EXIT_UNALLOCATED_ARRAY)
        end if
      
    END SUBROUTINE reajust_index    
    
     
    
! ----------------------------------------------------------------------
! index_of_ones_matrix
! ----------------------------------------------------------------------
    SUBROUTINE index_of_ones_matrix (res1,indexvector)
        IMPLICIT NONE
        INTEGER, DIMENSION(:,:), ALLOCATABLE, INTENT(IN) :: res1
        INTEGER, DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: indexvector
        INTEGER :: i,j, cont, cont2, DIMEN(2)
        
        if (ALLOCATED(res1) .and. ALLOCATED(indexvector)) then
            cont = 1
            cont2 = 1
            DIMEN = shape(res1)
            indexvector = indexvector * 0
            do i = 1, DIMEN(1)
                do j = 1, DIMEN(2)
                    if (res1(i, j) .eq. 1) then
                        indexvector(cont) = cont2
                        cont = cont + 1
                    end if
                    cont2 = cont2 + 1
                end do
            end do
        else
            print *, "ERROR : array not allocated in index_of_ones_matrix"
            CALL EXIT(HPCOPT_EXIT_UNALLOCATED_ARRAY)
        end if
        
    END SUBROUTINE index_of_ones_matrix    
    


! ----------------------------------------------------------------------
! return_values_matrix_index
! ----------------------------------------------------------------------

    SUBROUTINE return_values_matrix_index (vx,hyperx,aaa)
        IMPLICIT NONE
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:,:), ALLOCATABLE, INTENT(IN) :: hyperx
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:,:), ALLOCATABLE, INTENT(INOUT) :: vx
        INTEGER, DIMENSION(:,:), ALLOCATABLE, INTENT(IN) :: aaa
        INTEGER :: DIMEN(2), i, j
        
        DIMEN  = shape(hyperx)
        
        if ( ALLOCATED(vx) .and. ALLOCATED(hyperx) .and. ALLOCATED(aaa) ) then
        do i=1,DIMEN(1)
            do j=1,DIMEN(2)
                if (aaa(i,j) .EQ. 1 ) then
                    vx(i,j) = hyperx(i,j)
                end if
            end do
        end do
        else 
            print  *,"ERROR : array not allocated in return_values_matrix_index"
            CALL EXIT(HPCOPT_EXIT_UNALLOCATED_ARRAY)
        end if
        
        
        
    END SUBROUTINE return_values_matrix_index
    
    
! ----------------------------------------------------------------------
! set_one_matrix
! ----------------------------------------------------------------------    
    SUBROUTINE set_one_matrix(matrix,vector, onesm) 
        ! argument declarations
                IMPLICIT NONE;
                REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:,:), INTENT(INOUT), ALLOCATABLE:: matrix
                REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), INTENT(INOUT), ALLOCATABLE:: vector
                INTEGER, DIMENSION(:,:), ALLOCATABLE, INTENT(INOUT) :: onesm
                INTEGER :: DIMEN(2), contvect, i, j
                
                DIMEN = SHAPE(matrix)
                contvect = 1
                matrix = 0
                DO i=1,DIMEN(1)
                    DO j=1,DIMEN(2)
                        IF (onesm(i,j) .EQ. 1) THEN
                            matrix(i,j) = vector(contvect)
                            contvect = contvect  +  1
                        END IF
                    END DO
                END DO
        
    END SUBROUTINE set_one_matrix
    
    
! ----------------------------------------------------------------------
! random_det_Vector_SEED_10
! ----------------------------------------------------------------------
        SUBROUTINE random_det_Vector_SEED_10(X,D,contador,M)
        ! argument declarations
                IMPLICIT NONE;
                INTEGER :: i
                INTEGER, INTENT(INOUT) :: contador
                REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), INTENT(INOUT), ALLOCATABLE:: X        
                INTEGER, INTENT(IN) :: D
        ! local variable declarations
                REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE, INTENT(IN) :: M
                

        
                DO i=1,D          
                    if (contador .GE. 10000) then
                        contador = 1
                    end if
                    X(i) =  M(contador)
                        contador = contador + 1
                END DO

        END SUBROUTINE random_det_Vector_SEED_10           
      
        
! ----------------------------------------------------------------------
! random_Vector_SEED
! ----------------------------------------------------------------------
        SUBROUTINE random_det_Vector_SEED(X, D, Xl, Xu, contador,M)
        ! argument declarations
                IMPLICIT NONE;
                REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE, INTENT(IN):: Xl, Xu
                REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE, INTENT(INOUT):: X
                REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE, INTENT(IN) :: M
                
                INTEGER, INTENT(IN):: D                 
                INTEGER, INTENT(INOUT) :: contador
                ! local variable declarations
                REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)):: random
                
                INTEGER :: i
                

        
                DO i=1,D                
                     if (contador .GE. 10000) then
                        contador = 1
                     end if
                    random = M(contador)
                    contador = contador +1
                        X(i) = (Xu(i)-Xl(i))*random+Xl(i) 
                END DO

        END SUBROUTINE random_det_Vector_SEED   
        
! ----------------------------------------------------------------------
! random_Vector_5
! ----------------------------------------------------------------------
    SUBROUTINE random_det_Vector_5(X, D, Xl, Xu, cont, contador, M)
    ! argument declarations
        IMPLICIT NONE;
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE, INTENT(IN):: Xl, Xu
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE, INTENT(INOUT):: X
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE, INTENT(IN) :: M
        INTEGER, INTENT(INOUT) :: contador          
        INTEGER, INTENT(IN):: D, cont
        INTEGER :: i
    ! local variable declarations
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)):: random      
        

        
        DO i=1,D
            if (contador .GE. 10000) then
                contador = 1
            end if
            !CALL RANDOM_NUMBER(random)
            random = (M(contador) + REAL(cont,SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))-1 ) / 5
            contador = contador + 1
            X(i) = (Xu(i)-Xl(i))*random+Xl(i)
        END DO

    END SUBROUTINE random_det_Vector_5
    
! ----------------------------------------------------------------------
! random_Matrix_SEED
! ----------------------------------------------------------------------
        SUBROUTINE random_det_Matrix_SEED_10(X,sizei,sizej, contador,M)
        ! argument declarations
                IMPLICIT NONE;
                REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:,:), INTENT(INOUT), ALLOCATABLE:: X
                REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE, INTENT(IN) :: M
                INTEGER, INTENT(INOUT) :: contador  
                INTEGER, INTENT(IN) :: sizei, sizej
        ! local variable declarations
                INTEGER :: i,j
                

                
                DO j=1,sizej        
                    DO i=1,sizei
                        if (contador .GE. 10000) then
                            contador = 1
                        end if
                        X(i,j) = M(contador)
                        contador = contador + 1
                    END DO
                END DO

        END SUBROUTINE random_det_Matrix_SEED_10       
        
! ----------------------------------------------------------------------
! random_Matrix_SEED
! ----------------------------------------------------------------------
        SUBROUTINE random_det_NUMBER(num,contador,M)
        ! argument declarations
                IMPLICIT NONE;
                REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), INTENT(INOUT) :: num
        ! local variable declarations
                REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE, INTENT(IN) :: M
                INTEGER, INTENT(INOUT) :: contador  
                
                if (contador .GE. 10000) then
                    contador = 1
                end if
                        
                
                num = M(contador)
                contador = contador + 1

        END SUBROUTINE random_det_NUMBER        
    
    
! ----------------------------------------------------------------------
! rand_index
! ----------------------------------------------------------------------
! Index in 1..n from a uniform r in [0,1). gsl_rng_uniform can return 0.0,
! so CEILING(r*n) alone yields 0 and indexes past the front of the array.
        INTEGER FUNCTION rand_index(r, n)
            IMPLICIT NONE
            REAL(C_DOUBLE), INTENT(IN) :: r
            INTEGER, INTENT(IN) :: n

            rand_index = MIN(n, MAX(1, CEILING(r * REAL(n, C_DOUBLE))))

        END FUNCTION rand_index


! ----------------------------------------------------------------------
! draw_donors
! ----------------------------------------------------------------------
! The two donor indices of the SHADE current-to-pbest/1 mutation, drawn the
! way the MATLAB reference eLSHADEplus.m:579-607 draws them:
!
!     point1 in 1..dim_refset,                        point1 /= i
!     point2 in 1..dim_refset+current_size_archive,   point2 /= i, /= point1
!
! NEITHER excludes pbest. MATLAB tests only rep = (p1 == p0) for the first and
! rep = ((p2 == p1) | (p2 == p0)) for the second; adding "/= pbest" shrinks the
! choice set and biases it, and the bias GROWS as LPSR shrinks the population
! towards min_population = 4. shade.f90 and coshade.f90 both call this routine
! so the two methods cannot drift apart again -- they had, coshade keeping the
! pre-b9c4a4f exclusions after shade dropped them.
!
! point2 indexes population + archive: a value above dim_refset is an archive
! entry, which is why the caller offsets it before reading.
!
! Both loops terminate because each has strictly more candidates than
! exclusions: dim_refset >= 4 against one excluded index for point1, and
! dim_refset + current_size_archive >= 4 against two for point2. LPSR floors
! the population at SHADE_MIN_POPULATION = 4, so a normal run always has them.
!
! DEGENERATE POPULATIONS. If it ever does not -- a cooperative migration that
! shrinks dim_refset, an input that asks for a refset of 1 -- there is no legal
! draw at all and the rejection loops would spin FOREVER, with no output and no
! crash to point at. The contract for that case is the pair
!
!     point1 = point2 = i
!
! which no legal draw can produce (both exclude i), so the caller recognises it
! and skips the mutation for that individual, leaving the child equal to its
! parent for one generation. Reported, not silent: one line per occurrence
! would flood a log at dim_refset per generation, so the callers own the
! decision and this routine stays out of the RNG stream on the degenerate path.
        SUBROUTINE draw_donors(exp1, i, dim_refset, current_size_archive, point1, point2)
            IMPLICIT NONE
            TYPE(C_PTR), INTENT(INOUT) :: exp1
            INTEGER, INTENT(IN) :: i, dim_refset, current_size_archive
            INTEGER, INTENT(OUT) :: point1, point2

            ! Two nested conditions in one .OR. is safe (no allocatable is
            ! dereferenced), but the two cases are separate facts: too few
            ! individuals for point1, too few individuals plus archive entries
            ! for point2.
            if ((dim_refset .LT. 2) .OR. ((dim_refset + current_size_archive) .LT. 3)) then
                point1 = i
                point2 = i
                RETURN
            end if

            point1 = i
            do while (point1 .EQ. i)
                point1 = rand_index(RETURN_RANDOM_NUMBER(exp1), dim_refset)
            end do

            point2 = i
            do while ((point2 .EQ. i) .OR. (point2 .EQ. point1))
                point2 = rand_index(RETURN_RANDOM_NUMBER(exp1), &
                         dim_refset + current_size_archive)
            end do

        END SUBROUTINE draw_donors


! ----------------------------------------------------------------------
! solver_is_configured
! ----------------------------------------------------------------------
! Did the input actually name a local solver?
!
! opts1%localoptions%solver is a CHARACTER(len=20, kind=C_CHAR) buffer that the
! C side fills with hpcopt_copy_fortran_str, so an absent <solver> arrives as a
! NUL in byte 1 followed by whatever the buffer held (blanks). LEN_TRIM of that
! is 1, not 0 -- a NUL is not a blank -- so the obvious
! "LEN_TRIM(solver) .GT. 0" test calls an unconfigured run configured. Answer
! it the way C does: the string ends at the first NUL, and the solver is
! configured only if something other than a blank comes before it.
        LOGICAL FUNCTION solver_is_configured(solver)
            IMPLICIT NONE
            ! KIND=C_CHAR, like the buffers the callers pass: the string this
            ! inspects was written by C and is compared against C_NULL_CHAR.
            CHARACTER(LEN=*, KIND=C_CHAR), INTENT(IN) :: solver
            INTEGER :: i

            solver_is_configured = .FALSE.
            DO i = 1, LEN(solver)
                if (solver(i:i) .EQ. C_NULL_CHAR) EXIT
                if (solver(i:i) .NE. ' ') then
                    solver_is_configured = .TRUE.
                    EXIT
                end if
            END DO

        END FUNCTION solver_is_configured


! ----------------------------------------------------------------------
! solver_name_len
! ----------------------------------------------------------------------
! Length of the solver name in that same buffer, stopping at the C
! terminator. TRIM only strips blanks, so TRIM("dhc"//NUL//blanks) is
! "dhc"//NUL and writing it puts a NUL in the middle of the log line.
        INTEGER FUNCTION solver_name_len(solver)
            IMPLICIT NONE
            ! KIND=C_CHAR, as in solver_is_configured above.
            CHARACTER(LEN=*, KIND=C_CHAR), INTENT(IN) :: solver
            INTEGER :: i

            i = INDEX(solver, C_NULL_CHAR)
            if (i .EQ. 0) then
                solver_name_len = LEN_TRIM(solver)
            else
                solver_name_len = LEN_TRIM(solver(1:i-1))
            end if

        END FUNCTION solver_name_len

        ! The two arms of a roulette, from <local_solvers>. The parser stored
        ! the field canonical, "a,b" with no blanks and a NUL terminator, and
        ! refused anything but two whitelisted names, so this only splits: it
        ! returns how many names it found (0 for an absent field, which is a
        ! NUL in byte 1) and never decides a default. The names come back
        ! blank-padded, without the NUL, ready for opts1%localoptions%solver.
        INTEGER FUNCTION local_solver_pair(list, a, b)
            IMPLICIT NONE
            CHARACTER(LEN=*, KIND=C_CHAR), INTENT(IN) :: list
            CHARACTER(LEN=*, KIND=C_CHAR), INTENT(OUT) :: a, b
            INTEGER :: n, c

            a = ' '
            b = ' '
            n = INDEX(list, C_NULL_CHAR) - 1
            if (n .LT. 0) n = LEN_TRIM(list)
            local_solver_pair = 0
            if (n .EQ. 0) RETURN
            c = INDEX(list(1:n), ',')
            if (c .EQ. 0) then
                a = list(1:n)
                local_solver_pair = 1
            else
                a = list(1:c-1)
                b = list(c+1:n)
                local_solver_pair = 2
            end if
        END FUNCTION local_solver_pair



! ----------------------------------------------------------------------
! shade_derived_sizes
! The sizes the SHADE kernel derives from the population size np, computed
! as eLSHADE+ computes them, in one place so that shade.f90 and coshade.f90
! cannot drift apart -- and so that the recomputation after an LPSR shrink
! cannot drift from the initial one:
!   h     = 5                      eLSHADEplus_defaults.m:30
!   pbest = max(round(0.1*np), 2)  eLSHADEplus.m:609
!   arch  = ceil(1.4*np)           eLSHADEplus.m:508
! NINT is MATLAB round (half away from zero), which CEILING is not: for
! np = 8 both give 2 only because of the floor, but round(0.1*np) and
! ceil(0.1*np) differ by one slot for most np. Likewise CEILING(1.4*np) is
! not INT(1.4*np): truncation lost one archive slot whenever 1.4*np was not
! a whole number.
! ----------------------------------------------------------------------
        PURE SUBROUTINE shade_derived_sizes(np, h, pbest, arch)
            IMPLICIT NONE
            INTEGER, INTENT(IN)  :: np
            INTEGER, INTENT(OUT) :: h, pbest, arch

            h     = SHADE_MEMORY_SIZE
            pbest = MAX(2, NINT(0.1d0 * np))
            arch  = CEILING(1.4d0 * np)

        END SUBROUTINE shade_derived_sizes


! ----------------------------------------------------------------------
! shade_next_population_size
! Linear population size reduction (LPSR): the population size the budget
! consumed so far calls for, following whichever budget binds.
! eLSHADE+ picks the branch by which stop criterion the user gave
! (eLSHADEplus.m:694-699):
!   NPnext = ceil((NPmin-NP0)*toc/maxtime      + NP0)   when maxtime is given
!   NPnext = ceil((NPmin-NP0)*nfuneval/maxeval + NP0)   otherwise
!   NP     = max(NPmin, NPnext)
! In this library both budgets always carry a value: problem_specifications
! fills the one the user left out with 1e12. So the branch cannot be read off
! the input, and the fraction taken here is the larger of the two ratios, the
! budget closest to exhaustion. When one budget is the 1e12 sentinel its ratio
! is ~0 and MAX() reduces to exactly the MATLAB branch; when the user gives
! both, the population reaches NPmin as the run reaches its first stop, which
! is what LPSR is for.
! A ratio is only formed for a budget that is positive, so a budget still at
! its -1 default contributes 0 rather than a negative or a division trap, and
! the fraction is clamped to [0,1] so an overrun cannot drive the size below
! NPmin from underneath (NINT on an overrun used to return large negatives,
! which only the old .GT. NPmin guard hid).
! The result is clamped from above as well, at np_max: LPSR only ever shrinks,
! so the size returned never exceeds the population the caller already holds.
! CEILING, not NINT: MATLAB ceil() is what eLSHADE+ applies, and NINT rounds a
! half slot the other way.
! ----------------------------------------------------------------------
        PURE INTEGER FUNCTION shade_next_population_size(np_max, np_min, elapsed, &
                                                         maxtime, nfuneval, maxeval)
            IMPLICIT NONE
            INTEGER, INTENT(IN) :: np_max, np_min
            REAL(C_DOUBLE), INTENT(IN) :: elapsed, maxtime
            INTEGER(C_LONG), INTENT(IN) :: nfuneval
            INTEGER(C_LONG_LONG), INTENT(IN) :: maxeval
            REAL(C_DOUBLE) :: frac, frac_time, frac_eval

            frac_time = REAL(0.0, C_DOUBLE)
            IF (maxtime .GT. REAL(0.0, C_DOUBLE)) THEN
                frac_time = elapsed / maxtime
            END IF

            frac_eval = REAL(0.0, C_DOUBLE)
            IF (maxeval .GT. 0_C_LONG_LONG) THEN
                frac_eval = REAL(nfuneval, C_DOUBLE) / REAL(maxeval, C_DOUBLE)
            END IF

            frac = MAX(frac_time, frac_eval)
            ! A NaN elapsed time or evaluation count must not reach CEILING.
            IF (frac .NE. frac) frac = REAL(0.0, C_DOUBLE)
            IF (frac .LT. REAL(0.0, C_DOUBLE)) frac = REAL(0.0, C_DOUBLE)
            IF (frac .GT. REAL(1.0, C_DOUBLE)) frac = REAL(1.0, C_DOUBLE)

            ! Precedence, when the two clamps disagree (np_max < np_min): np_max
            ! wins, because it is the population the caller actually holds, while
            ! np_min is only the size LPSR shrinks towards. Handing back a size
            ! larger than the refset in hand would index past the end of it.
            shade_next_population_size = MIN(np_max, MAX(np_min, &
                CEILING(REAL(np_min - np_max, C_DOUBLE) * frac + REAL(np_max, C_DOUBLE))))

        END FUNCTION shade_next_population_size


! ----------------------------------------------------------------------
! ls_budget_search_cap
! THE EVALUATIONS ONE LOCAL SEARCH MAY SPEND OUT OF WHAT IS LEFT OF THE BUDGET
! (saCeSS and COSHADE only: ssm_local_filters asks this only while the count
! exchange of ls_budget.c is armed, budgetcountarmed).
!
! For those two <maxevaluation> is the run's total over all ranks, and the stop
! is tested between iterations, never inside a local search: a search that
! started just under the budget would get its whole <evalmax> (PLANG shade: a
! dhc search started 110 evaluations short of it and spent 893). So a search
! gets at most this rank's share of what is left,
!     share = ceil(left / w),   left = maxeval - view,
! view the run's total as this rank knows it (ls_budget.c) and w the ranks that
! evaluate in the method's loop (NPROC - 1): its cap becomes the share whenever
! the share is the smaller, i.e. whenever left < w * cap. That is not only near
! the end of the run: when maxeval / w is below the cap (the campaign templates'
! <evalmax> 10000 with E 2e4 on 4 ranks) every search is capped from the first
! one. A search is skipped when nothing is left, or when the share is below the
! fewest evaluations its solver runs with (min_evals: nl2sol and misqp lift a
! smaller cap to their floor, and warn), since it would spend that floor
! whatever cap it is handed; with a budget per rank that small, that too holds
! from the first search.
!
!   cap        the search's cap as configured (<evalmax>, evals_per_iter). Not
!              positive is left alone: 0 is how misqp and NLopt are told to run
!              uncapped and dhc reads it as a cap of zero, and neither meaning
!              is this routine's to reinterpret, so a search configured with
!              <evalmax> 0 is never capped by the share (the skip still
!              applies).
!   maxeval    <maxevaluation>; not positive means no evaluation budget.
!   view, w    see above; w < 1 counts as 1.
!   min_evals  the solver's floor; < 1 counts as 1.
!   cap_out    the cap for this one search: cap, or the share when smaller.
!   skip       .TRUE. when the search must not run.
!
! For the regular searches only (ssm_local_filters): the final refinement keeps
! its <evalmax>. Everything in INTEGER(C_LONG_LONG): maxeval is one, and a view
! near a 1e10 budget does not fit the default INTEGER the cap is.
! ----------------------------------------------------------------------
        PURE SUBROUTINE ls_budget_search_cap(cap, maxeval, view, w, min_evals, cap_out, skip)
            IMPLICIT NONE
            INTEGER, INTENT(IN) :: cap, w
            INTEGER(C_LONG_LONG), INTENT(IN) :: maxeval, view, min_evals
            INTEGER, INTENT(OUT) :: cap_out
            LOGICAL, INTENT(OUT) :: skip
            INTEGER(C_LONG_LONG) :: left, share, ww, floor_evals

            cap_out = cap
            skip = .FALSE.
            IF (maxeval .LE. 0_C_LONG_LONG) RETURN

            left = maxeval - view
            IF (left .LE. 0_C_LONG_LONG) THEN
                skip = .TRUE.
                RETURN
            END IF

            ww = MAX(1_C_LONG_LONG, INT(w, C_LONG_LONG))
            share = left / ww
            IF (MOD(left, ww) .NE. 0_C_LONG_LONG) share = share + 1_C_LONG_LONG
            floor_evals = MAX(1_C_LONG_LONG, min_evals)
            IF (share .LT. floor_evals) THEN
                skip = .TRUE.
                RETURN
            END IF

            IF (cap .LE. 0) RETURN
            ! share >= floor here, so share < cap is the only way a smaller cap
            ! comes out, and it then fits the INTEGER cap is.
            IF (share .LT. INT(cap, C_LONG_LONG)) cap_out = INT(share)

        END SUBROUTINE ls_budget_search_cap



! ----------------------------------------------------------------------
! shade_update_roulette_weight
! The weight the local-solver roulette gives the arm that just ran, from
! how much that run improved the best cost. This is the adaptation the
! "+" of eLSHADE+ names, and it was absent here: w1 and w2 were 1/3
! constants, so a local solver that never improved fbest kept a third of
! the local calls for the whole run and one that improved every time got
! no more than a third.
! eLSHADEplus.m:806-808 (dhc) and :817-819 (fmincon), identically:
!   improvement_rate = 1 - abs(fbest / max(eps, fbest_before))
!   w = min(improvement_rate, 0.9);  w = max(w, 0.1)
! EPSILON(1.0d0) is MATLAB eps, 2.2e-16.
!
! Controller decision (2026-09-12, replacing the calc_percentage-style
! shift this routine carried briefly): the rate is the plain relative
! decrease of the cost, taken over the MAGNITUDE of the cost before the
! call, not over a shifted reference --
!   rate = (fbest_before - fbest_after) / max(eps, abs(fbest_before))
! clipped to [0,1] and then to [0.1,0.9]. No shift, and no dependence on
! how far fbest_after happens to land from zero.
!
! FOR POSITIVE COSTS THIS IS IDENTICAL TO MATLAB'S EXPRESSION: with
! fbest_before > 0, abs(fbest_before) = fbest_before, and
!   1 - fbest_after/fbest_before = (fbest_before - fbest_after)/fbest_before
! is the same algebra as 1 - abs(fbest_after/fbest_before) whenever
! fbest_after >= 0 too (both sides equal 1 - fbest_after/fbest_before).
! validation/test_shade_roulette.f90's check_matlab_equivalence sweeps
! positive pairs against the literal MATLAB expression to pin this.
!
! DELIBERATE DIVERGENCE FROM MATLAB, NEGATIVE COSTS ONLY.
! MATLAB guards with max(eps, fbest_before), not max(eps, |fbest_before|),
! so on a negative fbest_before -- a log-likelihood, a BBOB function with
! a negative optimum, which is exactly the benchmark family shade runs --
! MATLAB's own denominator collapses to eps and every call scores the 0.1
! floor however well it did; that collapse is what the earlier
! calc_percentage-borrowed shift was written to avoid, and it is also
! avoided here, but by measuring the decrease against the SIZE of the
! incumbent cost instead of against a shifted, always-positive reference.
! The two repairs read the same live pair differently on purpose: taking
! abs(fbest_before) as the reference means the rate is exactly the
! fraction of the incumbent's own magnitude that went away, so a small
! absolute improvement on a large-magnitude incumbent scores small (a
! property the calc_percentage shift did not have, since its reference
! was the gap to the better cost, not the incumbent's size). This is the
! controller's explicit choice over the shifted convention; it is a
! divergence from MATLAB only for negative costs, never for positive
! ones, and only this negative branch differs from a plain port of
! MATLAB's formula with abs() added to its guard.
! validation/test_shade_roulette.f90 pins the negative-cost values by
! hand so any later change to either half is visible.
!
! The NaN guard is the same one the Lehmer weights carry: a NaN weight
! makes every roulette comparison false and disables that arm for the rest
! of the run. It is a SECOND deliberate divergence from MATLAB: there
! min(NaN, 0.9) returns 0.9 and max(0.9, 0.1) keeps it, so a NaN cost
! would PROMOTE the arm to the cap; here the rate is forced to 0 and the
! arm is demoted to the floor instead, where it stays samplable but stops
! attracting the local budget on the strength of a cost that is not a
! number.
! ----------------------------------------------------------------------
        PURE SUBROUTINE shade_update_roulette_weight(w, fbest_before, fbest_after)
            IMPLICIT NONE
            REAL(C_DOUBLE), INTENT(OUT) :: w
            REAL(C_DOUBLE), INTENT(IN)  :: fbest_before, fbest_after
            REAL(C_DOUBLE) :: improvement_rate, denominator

            ! The reference is the magnitude of the incumbent cost, not a
            ! shifted, sign-dependent value: this is what makes the negative-
            ! cost branch a plain "add abs()" divergence from MATLAB rather
            ! than a different scale altogether.
            denominator = MAX(EPSILON(REAL(1.0, C_DOUBLE)), ABS(fbest_before))
            improvement_rate = (fbest_before - fbest_after) / denominator
            ! x .NE. x, not a comparison against a NAN constant, which is
            ! never true under IEEE.
            IF (improvement_rate .NE. improvement_rate) THEN
                improvement_rate = REAL(0.0, C_DOUBLE)
            END IF
            ! A rate is the fraction of the cost that went away: a worse cost is
            ! no improvement, not a negative one, and nothing beats all of it.
            improvement_rate = MAX(REAL(0.0, C_DOUBLE), &
                                   MIN(REAL(1.0, C_DOUBLE), improvement_rate))

            w = MIN(improvement_rate, SHADE_ROULETTE_W_MAX)
            w = MAX(w, SHADE_ROULETTE_W_MIN)

        END SUBROUTINE shade_update_roulette_weight


! ----------------------------------------------------------------------
! shade_normalise_weights
! eLSHADEplus.m:828-832: after the arm that ran has been re-weighted, if
! the two weights add up to more than one they are both divided by their
! sum. The roulette reads w1 and 1-w2 as thresholds on one uniform draw,
! so a sum over one makes the two arms overlap: with w1 = w2 = 0.9 the
! nl2sol threshold 1-w2 = 0.1 sits below the dhc threshold 0.9 and 80 per
! cent of the draw belongs to both, resolved by whichever branch the IF
! tests first. The division keeps the ratio between the arms and leaves
! the remainder, 1-(w1+w2), as the probability of skipping the local
! search altogether.
! Strictly greater than one, as in MATLAB: a sum of exactly one is a legal
! state where the skip branch simply has probability zero.
! The floor is reimposed after the division, which MATLAB does not do: the
! division is the one place a weight can leave [W_MIN, W_MAX] after
! shade_update_roulette_weight has clipped it, and a weight under the floor
! is an arm drifting towards never being drawn again. For every state the
! update routine can produce the reimposition is provably a no-op -- if
! w2/sw < W_MIN then w1/sw > 1-W_MIN = W_MAX, which needs w1 > W_MAX, and
! the update clips w1 at W_MAX -- so it cannot push the sum back over one.
! That proof rests on W_MIN + W_MAX <= 1, which validation/
! test_shade_roulette.f90 asserts outright.
! ----------------------------------------------------------------------
        PURE SUBROUTINE shade_normalise_weights(w1, w2)
            IMPLICIT NONE
            REAL(C_DOUBLE), INTENT(INOUT) :: w1, w2
            REAL(C_DOUBLE) :: sw

            sw = w1 + w2
            IF (sw .GT. REAL(1.0, C_DOUBLE)) THEN
                w1 = w1 / sw
                w2 = w2 / sw
                w1 = MAX(w1, SHADE_ROULETTE_W_MIN)
                w2 = MAX(w2, SHADE_ROULETTE_W_MIN)
            END IF

        END SUBROUTINE shade_normalise_weights

! ----------------------------------------------------------------------
! apply_bound_rule
! One child coordinate outside [lb, ub], corrected by the rule the worker
! drew. Coordinates inside the box are never touched; a fixed coordinate
! (lb == ub) is pinned. Rule 5 is what shadebounds_ (evaluationinterface.c
! :89-101) computes, WITH ONE DIFFERENCE: a fixed coordinate is pinned to lb by
! the test above before any rule runs, where shadebounds_ has no such test and
! would return the midpoint (ub + parent)/2 for it. Rule 2 reflects once and
! clips if the reflection overshoots.
! ----------------------------------------------------------------------
        SUBROUTINE apply_bound_rule(exp1, rule, x, parent, lb, ub)
            IMPLICIT NONE
            TYPE(C_PTR), INTENT(INOUT) :: exp1
            INTEGER, INTENT(IN) :: rule
            REAL(C_DOUBLE), DIMENSION(:), INTENT(INOUT) :: x
            REAL(C_DOUBLE), DIMENSION(:), INTENT(IN) :: parent, lb, ub
            INTEGER :: j
            REAL(C_DOUBLE) :: w

            DO j = 1, SIZE(x)
                if (lb(j) .EQ. ub(j)) then
                    x(j) = lb(j)
                    CYCLE
                end if
                if ((x(j) .GE. lb(j)) .AND. (x(j) .LE. ub(j))) CYCLE
                SELECT CASE (rule)
                CASE (BOUND_RULE_REFLECT)
                    if (x(j) .LT. lb(j)) then
                        x(j) = 2.0d0 * lb(j) - x(j)
                    else if (x(j) .GT. ub(j)) then
                        x(j) = 2.0d0 * ub(j) - x(j)
                    end if
                    x(j) = MIN(ub(j), MAX(lb(j), x(j)))
                CASE (BOUND_RULE_RANDOM)
                    x(j) = lb(j) + RETURN_RANDOM_NUMBER(exp1) * (ub(j) - lb(j))
                CASE (BOUND_RULE_WRAP)
                    w = ub(j) - lb(j)
                    x(j) = lb(j) + MODULO(x(j) - lb(j), w)
                CASE (BOUND_RULE_MIDPOINT)
                    if (x(j) .LT. lb(j)) x(j) = (lb(j) + parent(j)) / 2.0d0
                    if (x(j) .GT. ub(j)) x(j) = (ub(j) + parent(j)) / 2.0d0
                CASE DEFAULT      ! BOUND_RULE_CLIP and any unknown id
                    x(j) = MIN(ub(j), MAX(lb(j), x(j)))
                END SELECT
            END DO
        END SUBROUTINE apply_bound_rule

END MODULE common_functions    
