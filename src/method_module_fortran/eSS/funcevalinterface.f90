!#define DETERMINISTIC 0

MODULE funcevalinterface
    USE iso_c_binding
    USE scattersearchtypes
    USE common_functions
#ifdef DETERMINISTIC
    USE HDF5   
#endif       
CONTAINS
! ----------------------------------------------------------------------
! SUBROUTINES SSM_EVALFC
! ----------------------------------------------------------------------
    FUNCTION ssm_evalfc(exp1, fitnessfunction,x,problem1, opts1, nconst, idopenmp) result(outt)
        IMPLICIT NONE
        TYPE(opts), INTENT(IN) :: opts1
        TYPE(problem), INTENT(IN) :: problem1
        TYPE(C_PTR), INTENT(INOUT) :: exp1
        TYPE(C_FUNPTR), INTENT(INOUT) :: fitnessfunction ! fobj
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: x
        INTEGER, INTENT(IN) :: nconst, idopenmp
        REAL(C_DOUBLE) :: value1
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: value_penalty, pena
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE :: nlc
        TYPE(outfuction) :: outt
        REAL(C_DOUBLE) :: callfitnessfunctionfortranopenmp
        ! Did the run-time budget guard refuse the call below instead of making
        ! it? ls_budget.c marks every call; asking is the only way to tell a
        ! point the guard skipped from a point the model could not evaluate,
        ! because both report the same DBL_MAX on purpose.
        INTEGER(C_INT) :: lsbudgetlastskipped
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:,:), ALLOCATABLE :: xcp
        
        !CALL setpoint(x)
        outt%include = 1
        outt%skipped = 0
   
 
        if (( problem1%int_var .GT. 0) .OR. (problem1%bin_var .GT. 0) ) then
            ALLOCATE(xcp(size(x),1))
            xcp(:,1) = x
            call ssm_round_int(xcp, problem1%int_var + problem1%bin_var, problem1%XL, problem1%XU)
            x = xcp(:,1)
            DEALLOCATE(xcp)
        end if
        
        ! Adjust to bounds
        ! The bound correction is inside the evaluation function
        if (nconst .GT. 0) then
            ! nconst, not problem1%ineq. The constraint vector holds the neq
            ! equalities first and then the ineq inequalities -- that is the
            ! layout init_inequality_constraints builds CL/CU for, it is what
            ! the C side writes (ineq+neq entries), and it is the size
            ! ssm_penalty_function requires to match size(CU) before it
            ! computes anything. Sized with ineq alone, a problem with
            ! equalities got neq doubles written past the end of the
            ! allocation on every evaluation, and the size mismatch made the
            ! penalty function return 0 for every point: infeasible solutions
            ! scored as feasible while the heap was being corrupted.
            ALLOCATE(nlc(nconst))
            nlc = REAL(0.0d0, KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))
            value1 = callfitnessfunctionfortranopenmp(fitnessfunction, exp1, x, size(x), problem1%XL, problem1%XU, nlc, idopenmp)

            pena = ssm_penalty_function(nlc,problem1%CL,problem1%CU, opts1%useroptions%tolc)
            value_penalty=REAL(value1,SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))+ &
                   REAL(opts1%useroptions%weight,SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) *pena
        else      
            value1 = callfitnessfunctionfortranopenmp(fitnessfunction, exp1, x, size(x), problem1%XL, problem1%XU, nlc, idopenmp)
            pena = REAL(0.0d0, SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))
            value_penalty=value1
        end if

        ! ONE definition of a failed evaluation, evaluation_failed in
        ! common_functions.f90, shared with shade and coshade. This site used
        ! three tests over its history and the one that shipped missed DBL_MAX,
        ! which is precisely what the PEtab seam returns for a point AMICI
        ! cannot integrate and what the AMIGO layer returns for a failed ODE
        ! solve: those points entered the refset as a cost of 1.8e308, could
        ! seed a local search from there, and were not counted in
        ! EVALUATION FAILED. See the predicate for the full argument.
        if ( lsbudgetlastskipped() .NE. 0 ) then
            ! NOT AN EVALUATION. The guard refused the point: no objective was
            ! called, nothing was computed, and the DBL_MAX it reported is a
            ! placeholder rather than a cost. It stays out of the reference set
            ! like a failure -- there is no cost to put there -- but it is not
            ! counted in EVALUATION FAILED and the callers do not count it in
            ! nfuneval. Counted as both, it swamped them: PEtab v4.0.0 at
            ! maxtime 120 reported 112,648 evaluations and 110,335 failures for
            ! ~2,313 real evaluations, and a finite <maxevaluation> was spent at
            ! ~40,000 skips a second by points nobody evaluated.
            outt%include = 0
            outt%skipped = 1
        else if ( evaluation_failed(value1) )  then
            outt%include = 0
            CALL sumfailevals(exp1)
        end if
        
!        print *, outt%value
        
        outt%value = REAL(value1,SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))
        outt%value_penalty = value_penalty
        outt%pena = pena
        ALLOCATE(outt%x(size(x)))
        outt%x = REAL(x,SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))
        if (nconst .GT. 0) then 
            ALLOCATE(outt%nlc(nconst))
            outt%nlc = REAL(nlc,SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))
        end if
        if (ALLOCATED(nlc) ) DEALLOCATE(nlc)
   
    END FUNCTION ssm_evalfc
    
    
! ----------------------------------------------------------------------
! SUBROUTINES SSM_PENALTY_FUNCTION
! ----------------------------------------------------------------------
    FUNCTION ssm_penalty_function(nlc,c_L,c_U,tolc) result (res)
        IMPLICIT NONE
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: nlc
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE, INTENT(IN) :: c_U, c_L
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), INTENT(IN) :: tolc
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: res
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE :: P
        INTEGER, DIMENSION(:), ALLOCATABLE :: index_result, a_index, b_index
        INTEGER :: auxsize, counter, i
        CHARACTER(len = 2) :: typesearch
        
        res = 0
        if (ALLOCATED(nlc)) then
            if (size(nlc) .GT. 0 ) then
                if (size(nlc) .eq. size(c_U)) then
                    ALLOCATE(index_result(size(nlc)))
                    typesearch = "LT"
                    index_result = compare_multiple_vector(nlc,c_L, auxsize, typesearch)
                    ALLOCATE(a_index(auxsize))
                    call index_of_ones(index_result, a_index)
                    CALL reajust_index(a_index)
                    DEALLOCATE(index_result)
                   
                    ALLOCATE(index_result(size(nlc)))
                    typesearch = "GT"
                    index_result = compare_multiple_vector(nlc,c_U,auxsize,typesearch)
                    ALLOCATE(b_index(auxsize))
                    call index_of_ones(index_result, b_index)
                    CALL reajust_index(b_index)
                    DEALLOCATE(index_result)       
                    ALLOCATE(P(size(a_index)+size(b_index)))
                    P=REAL(0.0d0 ,KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))
                    counter = 1
                    
                    do i=1, size(a_index)
                       P(counter)=(c_L(a_index(i))-nlc(a_index(i)))
                       counter=counter+1
                    end do
                    
                    do i=1, size(b_index)
                       P(counter)=(nlc(b_index(i))-c_U(b_index(i)))
                       counter=counter+1
                    end do
                
                end if
            end if
            
            ! Nested, not `ALLOCATED(P) .and. maxval(P) .GT. tolc`: Fortran does
            ! not promise to stop evaluating an .and. once the left operand is
            ! false, and gfortran does not. P is left unallocated by every path
            ! that skips the block above -- a constraint vector whose length
            ! does not match CL/CU is the one that happens in practice -- and
            ! taking maxval of it reads through an unset descriptor. It fails as
            ! a segfault when the memory happens to be unmapped and as a silent
            ! wrong penalty when it does not.
            res = REAL(0.0d0, KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))
            if ( ALLOCATED(P) ) then
                if ( size(P) .GT. 0 ) then
                    if ( maxval(P) .GT. tolc ) res = maxval(P)
                end if
            end if
           
   
            if (ALLOCATED(P) ) DEALLOCATE(P)
            if (ALLOCATED(a_index) ) DEALLOCATE(a_index)
            if (ALLOCATED(b_index) ) DEALLOCATE(b_index)
        end if
            
    END FUNCTION ssm_penalty_function    
    
    
! ----------------------------------------------------------------------
! SUBROUTINES SSM_ROUND_INT
! ----------------------------------------------------------------------
    SUBROUTINE ssm_round_int(x, index1, x_L, x_U)
        IMPLICIT NONE
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:,:), ALLOCATABLE, INTENT(INOUT) :: x
        INTEGER, INTENT(IN) :: index1
        REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE, INTENT(IN) :: x_L, x_U
        INTEGER, DIMENSION(:), ALLOCATABLE :: index_vector
        INTEGER :: index2, i, DIMEN(2)
        
        DIMEN = shape(x)
        index2 = DIMEN(1)-index1+1
        ALLOCATE(index_vector(index1))
        index_vector = (/ (i, i = index2, DIMEN(1) ) /)  
        
        do i=1,DIMEN(2)
            x(index_vector,i) = x_L(index_vector)+floor(0.5+x(index_vector,i)-x_L(index_vector))
        end do
    END SUBROUTINE ssm_round_int
    
    
! ----------------------------------------------------------------------
! SUBROUTINES destroy_outfuction
! ----------------------------------------------------------------------          
    SUBROUTINE destroy_outfuction(outfunct)
        TYPE(outfuction), INTENT(INOUT) :: outfunct
        
        if ( ALLOCATED(outfunct%x) ) DEALLOCATE(outfunct%x)
        if ( ALLOCATED(outfunct%nlc) ) DEALLOCATE(outfunct%nlc)
    END SUBROUTINE destroy_outfuction
    
END MODULE funcevalinterface
