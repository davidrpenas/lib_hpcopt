#define TIMELOCAL 1

MODULE dhc_mod
    USE iso_c_binding
    USE scattersearchtypes
    USE common_functions
    USE funcevalinterface
CONTAINS


SUBROUTINE insert_in_bounds(xv)
    IMPLICIT NONE
    REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE, INTENT(INOUT):: xv
    CHARACTER(len = 2) :: typesearch
    INTEGER, DIMENSION(:), ALLOCATABLE :: indexfind
     
    typesearch = "LT"
    CALL find_in_vector(xv, 0d0, indexfind, typesearch)
    if (ALLOCATED(indexfind)) then
        CALL reajust_index(indexfind)
        xv(indexfind) = 0
        DEALLOCATE(indexfind)
    end if

    typesearch = "GT"
    CALL find_in_vector(xv, 1d0, indexfind, typesearch)
    if (ALLOCATED(indexfind)) then
        CALL reajust_index(indexfind)
        xv(indexfind) = 1
        DEALLOCATE(indexfind)
    end if

END SUBROUTINE insert_in_bounds



SUBROUTINE check_bounds(xvreal, XL, XU, pen2)
    IMPLICIT NONE
    REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE, INTENT(INOUT):: xvreal, XL, XU  
    INTEGER :: auxsize
    REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), INTENT(INOUT) :: pen2
    INTEGER, DIMENSION(:), ALLOCATABLE :: index_result2
    CHARACTER(len = 2) :: typesearch    
    INTEGER, DIMENSION(:), ALLOCATABLE :: aa
        

    ALLOCATE(index_result2( size(xvreal) ))
    typesearch = "LT"
    index_result2 = compare_multiple_vector(xvreal, XL, auxsize, typesearch)
    ALLOCATE(aa(auxsize))
    CALL index_of_ones(index_result2, aa)
    CALL reajust_index(aa)
    DEALLOCATE(index_result2)
    if (ALLOCATED(aa)) then
        pen2 = pen2 + SUM(XL(aa) - xvreal(aa))
        DEALLOCATE(aa)
    end if

    ALLOCATE(index_result2(size(xvreal)))
    typesearch = "GT"
    index_result2 = compare_multiple_vector(xvreal, XU, auxsize, typesearch)
    ALLOCATE(aa(auxsize))
    CALL index_of_ones(index_result2, aa)
    CALL reajust_index(aa)
    DEALLOCATE(index_result2)
    if (ALLOCATED(aa)) then
        pen2 = pen2 + SUM(xvreal(aa) - XU(aa))
        DEALLOCATE(aa)
    end if
END SUBROUTINE check_bounds              

! THE DENORMALISED POINT IS CLAMPED. dhc searches the unit box and maps a point
! back as xv*(XU-XL)+XL. At xv = 1 that is (XU-XL)+XL, which rounds above XU for
! some pairs of bounds (21 of the 143 of PLANG 3.0.0), so dhc handed the objective
! points outside the box by rounding (HPCOPT_CHECK_BOX found it). insert_in_bounds
! keeps xv in [0,1]; this keeps the mapped point in [XL,XU].
SUBROUTINE dhc_denormalise(xv, XL, XU, x)
    IMPLICIT NONE
    REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), INTENT(IN)  :: xv, XL, XU
    REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), INTENT(OUT) :: x
    x = MIN(XU, MAX(XL, xv * (XU - XL) + XL))
END SUBROUTINE dhc_denormalise

SUBROUTINE  dhc(problem1,exp1,opts1,fitnessfunction,X0,initsize,thres,budget,numeval,fx,moved)
        IMPLICIT NONE
        TYPE(problem), INTENT(INOUT) :: problem1
        TYPE(opts), INTENT(INOUT) :: opts1
        TYPE(C_PTR), INTENT(INOUT) :: exp1
        TYPE(C_FUNPTR), INTENT(INOUT) :: fitnessfunction 
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), INTENT(INOUT) :: initsize, fx
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE, INTENT(INOUT):: X0        
        INTEGER, INTENT(INOUT) :: budget
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), INTENT(INOUT) :: thres
        ! OTHER PARAMETERS
        INTEGER :: n_out, NDIM
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: pen2
        INTEGER(C_LONG), INTENT(INOUT) :: numeval
        ! .TRUE. once dhc has replaced its start with a better point. A search
        ! that never does hands back its start, and call_dhc then returns the
        ! caller's point itself: X0 below is the start NORMALISED, and its
        ! denormalisation at the end is the start only up to rounding.
        LOGICAL, INTENT(OUT) :: moved
        INTEGER(C_LONG) :: maxiter, iter
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE:: v,u,xreal,xv, xvreal, cxv, cx   
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: vvec, vr, fxv, penalty
        ! WHAT fxv HOLDS WHEN NO TRIAL IS PENDING: "worse than any start". It was
        ! 1d30, which a start's cost can exceed -- a finite huge sum of squares
        ! (mgh10 from (1, 4000, 35): 7.5e40), the library's "not evaluable"
        ! DBL_MAX, the run-time guard's refusal -- and then `fxv .GE. fx` was false
        ! before any trial: the inner loop never ran, nothing ever wrote xv, and
        ! the "improvement" branch below and the final block adopted the
        ! UNINITIALISED xv as the search's point (review of 2026-11-13: the result
        ! followed the heap's fill byte; valgrind, 720 uninitialised reads from
        ! ALLOCATE(xv)). DBL_MAX is above every start once a start that is not a
        ! cost is compared as DBL_MAX (below). For a start below 1d30 every
        ! comparison with the marker comes out as it did with 1d30, so those
        ! searches are unchanged, step for step.
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), PARAMETER :: NO_TRIAL = HUGE(1d0)
        REAL(C_DOUBLE) :: callfitnessfunctionfortranopenmp2
        INTEGER ::  exitwhile, exitwhile2, vi
        INTEGER(C_INT) :: mig, dest, cooperativempitestess
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: NAN
        INTEGER(C_INT) :: error, setNAN
        INTEGER(C_INT) :: checkcooperativemigrationcriteriacessinner
        INTEGER :: ii, NPROC
        INTEGER :: dist_criteria
        ! Run time budget. dhc used to stop only on its own evaluation counter
        ! (numeval .GE. budget) and on the cooperative migration test, so with a
        ! heavy objective a single local search ran past test.maxtime and the
        ! queue wall killed the job inside it. lsbudgetstop is the guard the C
        ! wrappers already use for nlopt/nl2sol/fides/cmaes (localsolvers.c);
        ! the safety reserve is the same LS_T_SAFETY = 3.0 they pass.
        INTEGER, EXTERNAL :: lsbudgetstop
        REAL(C_DOUBLE), PARAMETER :: LS_T_SAFETY = 3.0d0

        CALL getdistcriteria(exp1,dist_criteria)
 
        numeval = 0
        moved = .FALSE.
        error = setNAN(NAN)
        
        if ( (ALLOCATED(problem1%CL) ) .OR. (ALLOCATED(problem1%CU)) ) then
            n_out = 2
            ALLOCATE(cxv(problem1%ineq))
            ALLOCATE(cx(problem1%ineq))             
        else           
            n_out = 1
        end if
        
        NDIM = size(x0)

        ALLOCATE(v(NDIM))
        ALLOCATE(u(NDIM))
        ALLOCATE(xv(NDIM))
        ALLOCATE(xreal (NDIM) )
        ALLOCATE(xvreal(NDIM))
        ! Never read before the inner loop writes it (NO_TRIAL above guarantees
        ! that); set anyway, so that no path can ever hand back heap contents.
        xv = X0
        v = 0d0
        u = v
        vi = -1
        vvec = 1
        vr = - initsize
         
        CALL dhc_denormalise(X0, problem1%XL, problem1%XU, xreal)

        
        if (n_out .GT. 1) then
            fx = callfitnessfunctionfortranopenmp2(fitnessfunction, exp1, xreal, cx, 0)
            penalty = ssm_penalty_function(cx,problem1%CL,problem1%CU, opts1%useroptions%tolc)
            fx = fx + opts1%useroptions%weight * penalty
        else
            fx = callfitnessfunctionfortranopenmp2(fitnessfunction, exp1, xreal, cx, 0)
        end if
        
        numeval = numeval + 1
        ! A start whose cost is not a number, or +infinity, is compared as the
        ! library's "not evaluable", DBL_MAX: any trial with a finite cost below
        ! it is an improvement, and a search that finds none hands the start back
        ! (moved stays .FALSE.). A NaN would otherwise make every comparison false.
        if ((fx .NE. fx) .OR. (fx .GT. HUGE(fx))) fx = HUGE(fx)
        fxv = NO_TRIAL
        exitwhile2 = 0
        mig=0

        ! Site 0: the starting point, the one evaluation that had no budget test
        ! of any kind. The stop is expressed EXACTLY like the five numeval stops
        ! below -- vr pushed under the convergence threshold plus the loop flag
        ! -- so the exit path, and with it the x0/fx handed back, is the one that
        ! was already there. fxv is still NO_TRIAL here, which no start's cost
        ! exceeds, so the final "keep fxv if it beats fx" below cannot overwrite
        ! fx with it.
        ! And a budget the start point has already spent (<evalmax> 1) is
        ! spent: no neighbour is evaluated (see "AT MOST budget" below).
        if (numeval .GE. budget) then
            vr = thres/10d0
            exitwhile2 = 1
        else if (lsbudgetstop(exp1, LS_T_SAFETY) .NE. 0) then
            vr = thres/10d0
            exitwhile2 = 1
        end if
       ! !print *, "ABS(vr)", ABS(vr), ".GE.", "thres", thres,"exitwhile2",exitwhile2
        do while (( ABS(vr) .GE. thres  ) .AND. (exitwhile2 .NE. 1) .AND. (mig .NE. 1) ) 
            
          if (mig .NE. 1) THEN  
            if (ABS(vr) .LT. 2d0*thres ) then 
                maxiter = 2 * NDIM
            else
                maxiter = 2
            end if
            iter = 0
            exitwhile = 0
                    
            do while ( (fxv .GE. fx ) .AND. ( iter .LT. maxiter ) .AND.(exitwhile .NE. 1) .AND. (mig .NE. 1))
#ifdef MPI2        
             CALL setNPROC(exp1, NPROC)
             if (dist_criteria .EQ. 1) then
                do ii=1,NPROC
                        dest = ii-1
                        mig = cooperativempitestess(exp1, dest )
                        if (mig .eq. 1) then
                                EXIT
                        end if
                end do 
!                if (mig .NE. 1) mig =  checkcooperativemigrationcriteriacessinner(exp1);
             end if
#endif 
            if (mig .NE. 1) then
                if (iter .EQ. 0) then
                    xv = x0
                else
                    xv(vi+1)=xv(vi+1)-vr
                end if
                if (vvec .EQ. 1) vvec = 0
                vr = -vr
                if (vr .GT. 0) vi = MOD(vi+1, NDIM )
                
                xv(vi+1) = xv(vi+1)+vr
                
                CALL insert_in_bounds(xv)   

                CALL dhc_denormalise(xv, problem1%XL, problem1%XU, xvreal)

                if (n_out .GT. 1) then
                    fxv = callfitnessfunctionfortranopenmp2(fitnessfunction, exp1, xvreal, cxv, 0)
                    penalty = ssm_penalty_function(cxv,problem1%CL,problem1%CU, opts1%useroptions%tolc)
                    fxv = fxv + opts1%useroptions%weight * penalty
                else
                    fxv = callfitnessfunctionfortranopenmp2(fitnessfunction, exp1, xvreal, cxv, 0)
                end if 

                !print *, " 2 - fxv", fxv,"fx", fx, "vr", vr
                pen2 = 0d0
                
                CALL check_bounds(xvreal, problem1%XL, problem1%XU, pen2)               
                
                fxv = fxv + opts1%useroptions%weight * pen2
                
                numeval = numeval + 1
                iter=iter+1
                
                ! The SAME stop, now also on the run wall clock: one check per objective
                ! evaluation, with an identical body, so a timed-out local search leaves
                ! dhc through the exit path the evaluation budget already used and hands
                ! back exactly the x0/fx that path hands back.
                ! `else if` and not `.OR.`: Fortran does not short-circuit, so an `.OR.`
                ! would be free to call the guard a second time on the very evaluation
                ! that already stopped the search.
                if (numeval .GE. budget) then
                    vr=thres/10d0
                    exitwhile = 1
                else if (lsbudgetstop(exp1, LS_T_SAFETY) .NE. 0) then
                    vr=thres/10d0
                    exitwhile = 1
                end if
            end if    
            end do
            
            ! `fxv .EQ. NAN` does NOT detect a NaN: under IEEE every comparison
            ! against NaN is false, including equality with itself. And since
            ! `fxv .GE. fx` is also false for NaN, the whole condition failed and
            ! the point was ACCEPTED as an improvement in the else branch. The
            ! test that does work is `fxv .NE. fxv`, true only when fxv is NaN.
            if ( (fxv .NE. fxv) .OR. (fxv .GE. fx) ) then
                fxv = NO_TRIAL
                vr=vr/2d0
            else
                fx=fxv
                x0=xv
                moved = .TRUE.
              
                if (opts1%localoptions%iterprint .EQ. 1) print *, "****Nevals:",numeval,"Fobj:",fx
                ! AT MOST budget EVALUATIONS, the start's included. The inner
                ! loop's last evaluation can be the one that reaches the budget
                ! (or the run's time: exitwhile) AND an improvement; the step
                ! below then evaluated once more before the outer loop saw the
                ! stop, so a search could make budget + 1 evaluations (finding
                ! of the NIST verification, 2026-10-23: 54 of 324 searches from
                ! the official start points, 143 of 300 random starts on mgh10
                ! at K = 1). The improvement is kept, and nothing more is
                ! evaluated.
                if (exitwhile .EQ. 1) then
                    exitwhile2 = 1
                else if (iter==0) then
                    if (vvec .EQ. 1) then
                        u = u+v
                        v=v*2d0
                        xv=xv+v
                        vr=vr*2d0
                    else
                        u(vi+1)=u(vi+1)+vr     
                        vr=vr*2d0
                        xv(vi+1)=xv(vi+1)+vr                      
                    end if
                    
                    CALL insert_in_bounds(xv)
                       
                    CALL dhc_denormalise(xv, problem1%XL, problem1%XU, xvreal)
                    
                    if (n_out .GT. 1) then
                        fxv = callfitnessfunctionfortranopenmp2(fitnessfunction, exp1, xvreal,  cxv, 0)
                        penalty = ssm_penalty_function(cxv,problem1%CL,problem1%CU, opts1%useroptions%tolc)
                        fxv = fxv + opts1%useroptions%weight * penalty
                    else
                        fxv = callfitnessfunctionfortranopenmp2(fitnessfunction, exp1, xvreal,  cxv, 0)
                        !!print *, "      fxv 3", fxv                        
                    end if
                    !print *, " 3 - fxv", fxv,"fx", fx, "vr", vr
                    pen2=0d0
                    CALL check_bounds(xvreal, problem1%XL, problem1%XU, pen2)    
                        
                    fxv = fxv + opts1%useroptions%weight * pen2 
                    numeval=numeval+1
                    
                    ! Run wall clock, as at the first site above.
                    if (numeval .GE. budget) then
                        vr=thres/10d0
                        exitwhile2 = 1
                    else if (lsbudgetstop(exp1, LS_T_SAFETY) .NE. 0) then
                        vr=thres/10d0
                        exitwhile2 = 1
                    end if
                else    
                    xv=xv+u
                    xv(vi+1)=xv(vi+1)+vr
                    CALL insert_in_bounds(xv)
                    
                    CALL dhc_denormalise(xv, problem1%XL, problem1%XU, xvreal)
                    
                    if (n_out .GT. 1) then
                        fxv = callfitnessfunctionfortranopenmp2(fitnessfunction, exp1, xvreal,  cxv, 0)
                        penalty = ssm_penalty_function(cxv,problem1%CL,problem1%CU, opts1%useroptions%tolc)
                        fxv = fxv + opts1%useroptions%weight * penalty
                    else
                        fxv = callfitnessfunctionfortranopenmp2(fitnessfunction, exp1, xvreal, cxv, 0)
                    end if                    
                    
                    pen2=0d0
                    CALL check_bounds(xvreal, problem1%XL, problem1%XU, pen2)                      
                    !print *, " 4 - fxv", fxv,"fx", fx, "vr", vr
                    fxv = fxv + opts1%useroptions%weight * pen2 
                    numeval=numeval+1
                    
                    ! Run wall clock, as at the first site above.
                    if (numeval .GE. budget) then
                        vr=thres/10d0
                        exitwhile2 = 1
                    else if (lsbudgetstop(exp1, LS_T_SAFETY) .NE. 0) then
                        vr=thres/10d0
                        exitwhile2 = 1
                    end if
                    !!print *, "fxv4.2", fxv,"fx", fx, "vr", vr
                    ! Same case as above: `.EQ. NAN` detects nothing.
                    if ( ((fxv .NE. fxv) .OR. (fxv .GE. fx)) .AND. (exitwhile2 .NE. 1) ) then
                        u=0d0
                        xv=x0
                        u(vi+1)=vr              
                        vr=vr*2d0
                        xv(vi+1)=xv(vi+1)+vr   
                        
                        CALL insert_in_bounds(xv)   
                        CALL dhc_denormalise(xv, problem1%XL, problem1%XU, xvreal)
                        
                        if (n_out .GT. 1) then
                            fxv = callfitnessfunctionfortranopenmp2(fitnessfunction, exp1, xvreal, cxv, 0)
                            penalty = ssm_penalty_function(cxv,problem1%CL,problem1%CU, opts1%useroptions%tolc)
                            fxv = fxv + opts1%useroptions%weight * penalty
                        else
                            fxv = callfitnessfunctionfortranopenmp2(fitnessfunction, exp1, xvreal,  cxv, 0)
                        end if  
                        !print *, " 5 - fxv", fxv,"fx", fx, "vr", vr
                        pen2=0d0
                        CALL check_bounds(xvreal, problem1%XL, problem1%XU, pen2)                      
                        fxv = fxv + opts1%useroptions%weight * pen2 
                        numeval=numeval+1    
                        
                        ! Run wall clock, as at the first site above.
                        if (numeval .GE. budget) then
                            vr=thres/10d0
                            exitwhile2 = 1
                        else if (lsbudgetstop(exp1, LS_T_SAFETY) .NE. 0) then
                            vr=thres/10d0
                            exitwhile2 = 1
                        end if                        
                            
                    else 
                        if (exitwhile2 .NE. 1) then
                            X0=xv
                            fx=fxv
                            moved = .TRUE.
                            u(vi+1)=u(vi+1)+vr
                            v=2d0*u
                            vvec=1
                            xv=xv+v                       
                        
                            CALL insert_in_bounds(xv)   
                            CALL dhc_denormalise(xv, problem1%XL, problem1%XU, xvreal)                        
                        
                            if (n_out .GT. 1) then
                                fxv = callfitnessfunctionfortranopenmp2(fitnessfunction, exp1, xvreal,  cxv, 0)
                                penalty = ssm_penalty_function(cxv,problem1%CL,problem1%CU, opts1%useroptions%tolc)
                                fxv = fxv + opts1%useroptions%weight * penalty
                            else
                                fxv = callfitnessfunctionfortranopenmp2(fitnessfunction, exp1, xvreal, cxv, 0)
                            end if                          
                            pen2=0d0
                            CALL check_bounds(xvreal, problem1%XL, problem1%XU, pen2)  
                            fxv = fxv + opts1%useroptions%weight * pen2 
                            numeval=numeval+1
                        
                            ! Run wall clock, as at the first site above.
                            if (numeval .GE. budget) then
                                vr=thres/10d0
                                exitwhile2 = 1
                            else if (lsbudgetstop(exp1, LS_T_SAFETY) .NE. 0) then
                                vr=thres/10d0
                                exitwhile2 = 1
                            end if    
                        
                            vr=0d0
                            vr=SUM(v**2d0)
                            vr=SQRT(vr)
                        end if
                    end if
                end if
            end if
          end if  
        end do
        
        !print *, "END fx", fx
        
        ! `fxv .NE. NAN` was always true, i.e. dead code. Here the `.LT.` was
        ! already enough to reject a NaN, but the correct test is kept
        ! (`fxv .EQ. fxv`, false when NaN) so that it says what it does.
        if ((fxv .LT. fx) .AND. (fxv .EQ. fxv) .AND.( mig .NE. 1 ) ) then
            fx = fxv
            x0 = xv
            moved = .TRUE.
        end if
        
        xreal = x0
        CALL dhc_denormalise(xreal, problem1%XL, problem1%XU, x0)
        
        if (ALLOCATED(cxv)) DEALLOCATE(cxv)
        if (ALLOCATED(cx)) DEALLOCATE(cx)
        DEALLOCATE(v)
        DEALLOCATE(u)
        DEALLOCATE(xv)
        DEALLOCATE(xreal)
        DEALLOCATE(xvreal)

    END SUBROUTINE dhc
    
    
    
END MODULE dhc_mod
