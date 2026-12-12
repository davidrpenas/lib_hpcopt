MODULE misqp_interface
    USE iso_c_binding
    USE scattersearchtypes
    USE common_functions
    USE qsort_module
    USE funcevalinterface

#ifdef OPENMP
    USE omp_lib
#endif

!    USE MISQP
CONTAINS


! THE FINITE-DIFFERENCE STEP OF ONE COORDINATE STAYS IN THE BOX (both gradient
! helpers below). 1: forward by epsa, when x + epsa does not pass the upper
! bound -- the test the forward step always had; -1: backward by epsa, when
! x - epsa does not pass the lower one. A box narrower than the step on both
! sides: 2 / -2, the larger room left as the step, to the bound exactly. No room
! at all (lb == ub, a fixed parameter): 0, the derivative is 0 and nothing is
! evaluated. Until 2026-10 the backward step was taken whenever the forward one
! did not fit, and x - epsa < XL reached the objective (independent review).
INTEGER FUNCTION misqp_fd_direction(x, xl, xu, epsa)
    IMPLICIT NONE
    REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), INTENT(IN) :: x, xl, xu, epsa
    if (.NOT. (x + epsa .GT. xu)) then
        misqp_fd_direction = 1
    else if (x - epsa .GE. xl) then
        misqp_fd_direction = -1
    else if ((xu - x .GE. x - xl) .AND. (xu - x .GT. 0.0d0)) then
        misqp_fd_direction = 2
    else if (x - xl .GT. 0.0d0) then
        misqp_fd_direction = -2
    else
        misqp_fd_direction = 0
    end if
END FUNCTION misqp_fd_direction

! ls_stop is set to 1 when the run time budget ran out PART WAY THROUGH the
! finite-difference gradient. That gradient is ncont evaluations of the
! objective -- 116 of them for AMIGO B2 -- and nothing ever stopped it: nfunc
! was incremented here and only ever looked at on RUN_MISQP's ifail = -1 path,
! so a gradient started just before the deadline always ran to completion past
! it. The caller ends the local search on ls_stop, so the DF/DG left half
! refreshed here are never used for another MISQP step.
SUBROUTINE evaluate_gradient ( problem1,exp1,opts1, x, f,  g, ncont, nfunc, m, df, dg, fobj_mysqp, pass_misqp, &
    neq, fitnessfunction, ls_stop, row_src, row_sign, nraw  )
    IMPLICIT NONE
    TYPE(C_FUNPTR), INTENT(INOUT) :: fitnessfunction
    TYPE(C_FUNPTR), INTENT(INOUT) :: fobj_mysqp
    TYPE(problem), INTENT(INOUT) :: problem1
    TYPE(C_PTR), INTENT(INOUT) :: exp1
    TYPE(opts), INTENT(INOUT) :: opts1
    REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE, INTENT(INOUT)  :: x, g, df
    REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:,:), ALLOCATABLE, INTENT(INOUT)  :: dg
    REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE  :: x_aux
    REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), INTENT(INOUT)  :: f
    INTEGER, INTENT(INOUT) :: ncont, m, neq, pass_misqp
    INTEGER, INTENT(OUT) :: ls_stop
    INTEGER(C_LONG), INTENT(INOUT)  :: nfunc
    ! Which raw constraint feeds each MISQP row and with which sign; see
    ! misqp_constraint_map. nraw is the length of the RAW vector the benchmark
    ! writes, which is not m.
    INTEGER, DIMENSION(:), ALLOCATABLE, INTENT(IN) :: row_src
    REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE, INTENT(IN) :: row_sign
    INTEGER, INTENT(IN) :: nraw
    REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: eps, feps, epsa, epsi
    REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: callfitnessfunctionfortranopenmp2
    REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE :: wa1
    INTEGER :: index1, i, j, fd_dir
    LOGICAL :: backward
    ! The guard the C wrappers already use for nlopt/nl2sol/fides/cmaes
    ! (localsolvers.c), with the same LS_T_SAFETY = 3.0 safety reserve.
    INTEGER, EXTERNAL :: lsbudgetstop
    REAL(C_DOUBLE), PARAMETER :: LS_T_SAFETY = 3.0d0

    ls_stop = 0
    if ( pass_misqp .EQ. 1 ) then
        ! USAR fobj_mysqp
    else
        ALLOCATE(x_aux(size(x)))
        eps = REAL(1.0d-7,KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))
        index1=ncont
        feps=REAL(0d0,KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))
        ALLOCATE(wa1(nraw))
        wa1=0
        do i=1,index1
            epsa = eps * MAX( REAL(1d-5,KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) ,ABS(x(i)))
            ! A SCALE WHERE THE BOX REACHES 0. eps * max(1e-5, |x|) is a step
            ! of 1e-12 at x = 0 -- where a natural-variant variable sits when
            ! its box holds 0, and MISQP iterates sit on their bounds -- and
            ! the objective's own noise is then the derivative. For a box that
            ! holds 0 (XL <= 0 <= XU) and has a width W in (0, 1e10] the scale
            ! is max(1e-5, |x|, 1e-2 W), 1e-9 W at 0 (negative-variable review,
            ! 2026-10-23). A box away from 0 (XL > 0, or XU < 0) keeps |x| >=
            ! min(|XL|, |XU|) > 0 and the old step bit for bit; a width above
            ! 1e10 is no scale (PLANG's -1e24 sentinels) and keeps it too. The
            ! same rule in evaluate_gradient_parallel below.
            ! test_misqp_step_zero.f90, block 1zv.
            if ((problem1%XL(i) .LE. 0d0) .AND. (problem1%XU(i) .GE. 0d0) .AND. &
                (problem1%XU(i) - problem1%XL(i) .GT. 0d0) .AND. &
                (problem1%XU(i) - problem1%XL(i) .LE. 1d10)) &
                epsa = MAX(epsa, eps * (1d-2 * (problem1%XU(i) - problem1%XL(i))))
            epsi =REAL(1d0,KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))/epsa
            ! THE STEP STAYS IN THE BOX (misqp_fd_direction): the objective is never
            ! asked for a point outside it, and a one-sided difference the other way
            ! is as good a derivative. MISQP iterates sit on their bounds
            ! (misqp_clamp_iterate puts them there exactly).
            fd_dir = misqp_fd_direction(x(i), problem1%XL(i), problem1%XU(i), epsa)
            if (fd_dir .EQ. 0) then
                df(i) = 0.0d0
                do j=1,m
                    dg(j,i) = 0.0d0
                end do
                CYCLE
            end if
            backward = (fd_dir .LT. 0)
            x_aux(i) = x(i)
            select case (fd_dir)
            case (1)
                x(i) = x(i) + epsa
            case (-1)
                x(i) = x(i) - epsa
            case (2)
                epsa = problem1%XU(i) - x_aux(i)
                epsi = REAL(1d0,KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))/epsa
                x(i) = problem1%XU(i)
            case default
                epsa = x_aux(i) - problem1%XL(i)
                epsi = REAL(1d0,KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))/epsa
                x(i) = problem1%XL(i)
            end select
            feps = callfitnessfunctionfortranopenmp2(fitnessfunction, exp1, x, wa1, 0)
            nfunc = nfunc  + 1
            ! A NEIGHBOUR THAT COULD NOT BE EVALUATED HAS NO FINITE DIFFERENCE.
            ! feps is then the non-evaluable sentinel -- DBL_MAX, from a failed
            ! ODE solve or from the run-time budget guard refusing the point --
            ! and (feps - f) / epsa overflows to +infinity, which MISQP would
            ! take for a derivative and step along. There is nothing to salvage
            ! in the column, so end the gradient the way a spent budget ends it:
            ! ls_stop, which the caller already treats as "this local search is
            ! over and its half-refreshed DF/DG are not to be used".
            if ( evaluation_failed(feps) ) then
                x(i) = x_aux(i)
                ls_stop = 1
                EXIT
            end if
            if (backward) then
                df(i)=epsi*(f-feps)
            else
                df(i)=epsi*(feps-f)
            end if
            ! Column i of the Jacobian OF THE MISQP ROWS, not of the raw
            ! constraint vector: row j is the constraint misqp_constraint_map
            ! put in row j, and for an upper bound that is cu - nlc, whose
            ! derivative carries the opposite sign. This used to copy the raw
            ! Jacobian row for row, which is the same mistake the constraint
            ! vector itself carried.
            do j=1,m
                if (backward) then
                    dg(j,i) = row_sign(j) * epsi * (g(row_src(j))-wa1(row_src(j)))
                else
                    dg(j,i) = row_sign(j) * epsi * (wa1(row_src(j))-g(row_src(j)))
                end if
            end do
            x(i) = x_aux(i)
            ! One check per objective evaluation, gradient evaluations included.
            if (lsbudgetstop(exp1, LS_T_SAFETY) .NE. 0) then
                ls_stop = 1
                EXIT
            end if
        end do

        DEALLOCATE(wa1)
        DEALLOCATE(x_aux)
    end if


END SUBROUTINE evaluate_gradient

#ifdef OPENMP
! Same contract as evaluate_gradient above, including ls_stop. This is the one
! AMIGO actually takes (test.bench.openmp == 1), so the FD gradient has to be
! stoppable here too. It cannot EXIT -- a branch out of an OpenMP DO is illegal
! -- so the remaining iterations turn into no-ops instead, which leaves the same
! partially refreshed DF/DG the serial EXIT leaves, and the caller discards it
! the same way.
SUBROUTINE evaluate_gradient_parallel ( problem1,exp1,opts1, x, f,  g, ncont, nfunc, m, df, dg, fobj_mysqp, pass_misqp, &
    neq, fitnessfunction, ls_stop, row_src, row_sign, nraw  )
    IMPLICIT NONE
    TYPE(C_FUNPTR), INTENT(INOUT) :: fitnessfunction
    TYPE(C_FUNPTR), INTENT(INOUT) :: fobj_mysqp
    TYPE(problem), INTENT(INOUT) :: problem1
    TYPE(C_PTR), INTENT(INOUT) :: exp1
    TYPE(opts), INTENT(INOUT) :: opts1
    REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE, INTENT(INOUT)  :: x, g, df
    REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:,:), ALLOCATABLE, INTENT(INOUT)  :: dg
    REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE  :: x_aux
    REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), INTENT(INOUT)  :: f
    INTEGER, INTENT(INOUT) :: ncont, m, neq, pass_misqp
    INTEGER, INTENT(OUT) :: ls_stop
    INTEGER(C_LONG), INTENT(INOUT)  :: nfunc
    ! Same constraint-row map as the serial helper above, shared and read only.
    INTEGER, DIMENSION(:), ALLOCATABLE, INTENT(IN) :: row_src
    REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE, INTENT(IN) :: row_sign
    INTEGER, INTENT(IN) :: nraw
    REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: eps, feps, epsa, epsi
    REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: callfitnessfunctionfortranopenmp2
    REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE :: wa1
    INTEGER :: index1, i, j, IDPROC, fd_dir
    LOGICAL :: backward
    INTEGER, EXTERNAL :: lsbudgetstop
    REAL(C_DOUBLE), PARAMETER :: LS_T_SAFETY = 3.0d0

    ls_stop = 0
    if ( pass_misqp .EQ. 1 ) then
        ! USAR fobj_mysqp
    else
        eps = REAL(1.0d-7,KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))
        index1=ncont
        feps=REAL(0d0,KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))

  !$OMP PARALLEL DO SCHEDULE(DYNAMIC,1)  FIRSTPRIVATE(IDPROC) PRIVATE(i,epsa,epsi,feps,j,x_aux,wa1,backward,fd_dir) &
  !$OMP REDUCTION(+:nfunc) DEFAULT(SHARED)
        do i=1,index1
          ! Once the budget is gone the remaining columns are skipped rather
          ! than exited out of: see the note on the subroutine. Reading ls_stop
          ! unsynchronised is deliberate -- the only value ever written to it is
          ! 1, so a thread that misses it does one more evaluation and no more.
          ! The serial helper's step rule (misqp_fd_direction): a fixed parameter
          ! is not evaluated -- derivative 0 -- and no step leaves the box.
          fd_dir = 0
          if (ls_stop .EQ. 0) then
            epsa = eps * MAX(REAL(1d-5,KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) ,ABS(x(i)))
            ! The serial helper's scale where the box holds 0 (see there).
            if ((problem1%XL(i) .LE. 0d0) .AND. (problem1%XU(i) .GE. 0d0) .AND. &
                (problem1%XU(i) - problem1%XL(i) .GT. 0d0) .AND. &
                (problem1%XU(i) - problem1%XL(i) .LE. 1d10)) &
                epsa = MAX(epsa, eps * (1d-2 * (problem1%XU(i) - problem1%XL(i))))
            fd_dir = misqp_fd_direction(x(i), problem1%XL(i), problem1%XU(i), epsa)
            if (fd_dir .EQ. 0) then
                df(i) = 0.0d0
                do j=1,m
                    dg(j,i) = 0.0d0
                end do
            end if
          end if
          if ((ls_stop .EQ. 0) .AND. (fd_dir .NE. 0)) then
            ALLOCATE(wa1(nraw))
            ALLOCATE(x_aux(size(x)))
            IDPROC = OMP_GET_THREAD_NUM()
            wa1=0
            epsi=REAL(1d0,KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))/epsa
            x_aux=x
            backward = (fd_dir .LT. 0)
            select case (fd_dir)
            case (1)
                x_aux(i) = x(i) + epsa
            case (-1)
                x_aux(i) = x(i) - epsa
            case (2)
                epsa = problem1%XU(i) - x(i)
                epsi = REAL(1d0,KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))/epsa
                x_aux(i) = problem1%XU(i)
            case default
                epsa = x(i) - problem1%XL(i)
                epsi = REAL(1d0,KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))/epsa
                x_aux(i) = problem1%XL(i)
            end select
            feps = callfitnessfunctionfortranopenmp2(fitnessfunction, exp1, x_aux, wa1, IDPROC)
            nfunc = nfunc  + 1

            ! The same non-evaluable neighbour as in the serial helper above,
            ! and the same answer -- except that a branch out of an OpenMP DO is
            ! illegal, so the column is left alone and the remaining iterations
            ! turn into no-ops, exactly as they do when the budget runs out.
            if ( evaluation_failed(feps) ) then
                ls_stop = 1
            else if (backward) then
            df(i)=epsi*(f-feps)
            ! The MISQP rows, as in the serial helper above.
            do j=1,m
                dg(j,i) = row_sign(j) * epsi * (g(row_src(j))-wa1(row_src(j)))
            end do
            else
            df(i)=epsi*(feps-f)
            do j=1,m
                dg(j,i) = row_sign(j) * epsi * (wa1(row_src(j))-g(row_src(j)))
            end do
            end if
            DEALLOCATE(wa1)
            DEALLOCATE(x_aux)
            ! CRITICAL because ls_budget_stop keeps its bookkeeping in plain
            ! statics (ls_budget.c): it was written for one local search at a
            ! time per rank and is NOT thread safe. Serialising a clock read is
            ! nothing next to the ODE solve just above it.
            !$OMP CRITICAL (lsbudget_guard)
            if (lsbudgetstop(exp1, LS_T_SAFETY) .NE. 0) ls_stop = 1
            !$OMP END CRITICAL (lsbudget_guard)
          end if
        end do
 !OMP END PARALLEL DO
    end if

END SUBROUTINE evaluate_gradient_parallel
#endif

! MISQP'S ITERATE IS PUT BACK ON THE BOX before it is evaluated. The library
! (lib/misqp, third party) moves a variable onto a bound as x + (xl - x), which in
! floating point can land a few ulps outside: on AMIGO B2 it left 27 of 116
! variables 2 ulps below their lower bounds, and HPCOPT_CHECK_BOX stopped the run
! at the evaluation (2026-10-18). The objective is never handed a point outside
! [XL, XU], and the iterate MISQP continues from is the point that was evaluated.
SUBROUTINE misqp_clamp_iterate(x, xl, xu)
    IMPLICIT NONE
    REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), INTENT(INOUT) :: x
    REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), INTENT(IN) :: xl, xu
    x = MIN(xu, MAX(xl, x))
END SUBROUTINE misqp_clamp_iterate

SUBROUTINE fobj_misqp(fitnessfunction, exp1, x, g, neq, local_solver_vars, problem1)
   TYPE(local_solver_help_vars), INTENT(INOUT) :: local_solver_vars
   TYPE(C_PTR), INTENT(INOUT) :: exp1
   TYPE(C_FUNPTR), INTENT(INOUT) :: fitnessfunction   
   INTEGER, INTENT(IN) :: neq
   REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: g
   REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: x
   TYPE(problem), INTENT(INOUT) :: problem1 

!global n_fun_eval ccll ccuu n_upper n_lower

!c=[];

!if ~isempty(ccll) | ~isempty(ccuu)
!    [fx,ggg] = feval(fobj,x,varargin{:});
!else
!    [fx] = feval(fobj,x,varargin{:});
!    ggg=[];
!end
!n_fun_eval = n_fun_eval + 1;


!ninequ=length(n_upper);
!for i=1:ninequ
!    c=[c ccuu(n_upper(i))-ggg(n_upper(i))];
!end

!nineql=length(n_lower);
!for j=1:nineql
!    c=[c ggg(n_lower(j))-ccll(n_lower(j))];
!end

!cx=[ggg(1:neq) c];   

END SUBROUTINE fobj_misqp


! ----------------------------------------------------------------------
! FUNCTION misqp_continuous_count
! ----------------------------------------------------------------------
! How many of the n coordinates MISQP treats as continuous.
!
! MISQP partitions the point: the continuous coordinates come FIRST and the
! integer and binary ones LAST, which is the order the eSS already hands over.
! Confirmed against the library's own header print, decoded by intercepting its
! I/O on the dim-4 MINLP template (int_var 3, bin_var 0): it reports
! NCONT = 1, NINT = 3, NBIN = 0. Nothing has to be permuted.
!
! One subtraction, and it was written out twice -- in call_misqp
! (localsolver.f90) to size the evaluation-cap floor, and in RUN_MISQP to bound
! the finite-difference gradient loop. Two copies of the same partition is two
! chances for them to disagree, and a disagreement there is silent: the cap
! would be computed for one number of continuous coordinates and the gradient
! taken over another. Its own function so both sites read one rule, and so
! validation/test_misqp_mapping.f90 can pin the rule itself rather than
! recompute it and assert its own arithmetic.
FUNCTION misqp_continuous_count(n, int_var, bin_var) RESULT(ncont)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: n, int_var, bin_var
    INTEGER :: ncont

    ncont = n - int_var - bin_var
END FUNCTION misqp_continuous_count


! ----------------------------------------------------------------------
! SUBROUTINE misqp_constraint_map
! ----------------------------------------------------------------------
! Where each MISQP constraint row comes from, and with which sign.
!
! MISQP takes ONE constraint vector g(1:m): entries 1..me are the equalities,
! g_j(x) = 0, and the rest are inequalities in the form g_j(x) >= 0. What the
! benchmark hands back is the raw vector nlc, which the eSS bounds with
! CL <= nlc <= CU. The translation between the two is the one the
! commented-out MATLAB in fobj_misqp above spells out:
!
!   rows 1 .. neq             nlc(i)                       equalities, as they are
!   then, per N_UPPER(i)      CU(N_UPPER(i)) - nlc(N_UPPER(i))
!   then, per N_LOWER(j)      nlc(N_LOWER(j)) - CL(N_LOWER(j))
!
! which is exactly the row order the m and me RUN_MISQP computes already
! assume (m = neq + size(N_UPPER) + size(N_LOWER), me = neq).
!
! It was never applied. RUN_MISQP handed MISQP the RAW nlc, so on the shipped
! MINLP template (cl = -inf,-inf,-inf, cu = 8,10,5) MISQP was told
! "nlc >= 0" -- which every point of the box satisfies -- and the three real
! constraints were invisible to it. Measured with the library itself over 2000
! starting points on that problem: best feasible cost -34.44 with the raw
! vector against -40.9574, the declared optimum, with this map.
!
! Returned as a map (source index, sign, offset) rather than as a finished
! vector because the same rows have to be applied to the finite-difference
! Jacobian one column at a time, where only the sign survives:
! d(cu - nlc)/dx = -d(nlc)/dx.
SUBROUTINE misqp_constraint_map(CL, CU, N_UPPER, N_LOWER, neq, row_src, row_sign, row_off)
    IMPLICIT NONE
    REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE, INTENT(IN) :: CL, CU
    INTEGER, DIMENSION(:), ALLOCATABLE, INTENT(IN) :: N_UPPER, N_LOWER
    INTEGER, INTENT(IN) :: neq
    INTEGER, DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: row_src
    REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: row_sign
    REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: row_off
    INTEGER :: nu, nl, m, i, k

    nu = 0
    nl = 0
    if (ALLOCATED(N_UPPER)) nu = size(N_UPPER)
    if (ALLOCATED(N_LOWER)) nl = size(N_LOWER)
    m = neq + nu + nl

    IF (ALLOCATED(row_src)) DEALLOCATE(row_src)
    IF (ALLOCATED(row_sign)) DEALLOCATE(row_sign)
    IF (ALLOCATED(row_off)) DEALLOCATE(row_off)
    ! Exactly m rows, so size(row_src) IS the number of MISQP constraint rows
    ! and an unconstrained problem gets zero-size arrays rather than one row
    ! that does not exist.
    ALLOCATE(row_src(m))
    ALLOCATE(row_sign(m))
    ALLOCATE(row_off(m))
    row_src = 1
    row_sign = REAL(1d0,KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))
    row_off = REAL(0d0,KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))
    if (m .LT. 1) RETURN

    k = 0
    ! The equalities occupy slots 1..neq of CL/CU and of the raw vector, and
    ! MISQP takes them first through me.
    do i = 1, neq
        k = k + 1
        row_src(k) = i
        row_sign(k) = REAL(1d0,KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))
        row_off(k) = REAL(0d0,KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))
    end do
    do i = 1, nu
        k = k + 1
        row_src(k) = N_UPPER(i)
        row_sign(k) = REAL(-1d0,KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))
        row_off(k) = CU(N_UPPER(i))
    end do
    do i = 1, nl
        k = k + 1
        row_src(k) = N_LOWER(i)
        row_sign(k) = REAL(1d0,KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))
        row_off(k) = -CL(N_LOWER(i))
    end do

END SUBROUTINE misqp_constraint_map


! ----------------------------------------------------------------------
! SUBROUTINE misqp_map_constraints
! ----------------------------------------------------------------------
! The raw constraint vector of one point, in MISQP's rows. g_misqp may be
! longer than the map (MISQP's own array carries slack); only the first m
! entries are written.
SUBROUTINE misqp_map_constraints(nlc, row_src, row_sign, row_off, g_misqp)
    IMPLICIT NONE
    REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE, INTENT(IN) :: nlc
    INTEGER, DIMENSION(:), ALLOCATABLE, INTENT(IN) :: row_src
    REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE, INTENT(IN) :: row_sign, row_off
    REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: g_misqp
    INTEGER :: k

    do k = 1, size(row_src)
        g_misqp(k) = row_sign(k) * nlc(row_src(k)) + row_off(k)
    end do

END SUBROUTINE misqp_map_constraints


! ----------------------------------------------------------------------
! FUNCTION misqp_max_violation
! ----------------------------------------------------------------------
! The worst constraint violation of one point, measured on MISQP's OWN rows
! (g_misqp, as misqp_map_constraints builds them): entries 1..me are the
! equalities g_j(x) = 0 and the rest inequalities in the form g_j(x) >= 0. So
! an equality is violated by ABS(g), an inequality by -g when g is negative and
! not at all when it is positive.
!
! RUN_MISQP kept its best iterate by OBJECTIVE VALUE alone, which on a
! constrained problem systematically prefers the point that breaks a
! constraint: instrumented on the shipped MINLP template, searches returned
! fval = -45.58 with all three rows negative (violations 2.6 / 2.5 / 5.5) while
! the feasible iterate MISQP had found, worth -40.96, was thrown away. It was
! survivable only because the eSS re-evaluates the returned point through
! ssm_evalfc and adds the penalty -- so the lie was absorbed one level up
! instead of being fixed here.
!
! A zero-row problem has nothing to violate and gets 0, which makes every point
! feasible and leaves the unconstrained path exactly as it was.
FUNCTION misqp_max_violation(g_misqp, m, me) RESULT(viol)
    IMPLICIT NONE
    REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE, INTENT(IN) :: g_misqp
    INTEGER, INTENT(IN) :: m, me
    REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: viol, row
    INTEGER :: k

    viol = REAL(0d0,KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))
    if (m .LT. 1) RETURN
    if (.NOT. ALLOCATED(g_misqp)) RETURN

    do k = 1, m
        ! The NaN test goes FIRST, on the row itself. A NaN fails every
        ! comparison, so `g_misqp(k) .LT. 0d0` is false for it and the
        ! inequality branch below would classify it as "not negative, so not
        ! violated" and hand back a violation of zero -- a point with an
        ! unusable constraint reading as feasible. A row that is not a number
        ! is not a row anybody can call feasible.
        if (g_misqp(k) .NE. g_misqp(k)) then
            viol = HUGE(viol)
            RETURN
        end if
        if (k .LE. me) then
            row = ABS(g_misqp(k))
        else if (g_misqp(k) .LT. 0d0) then
            row = -g_misqp(k)
        else
            row = REAL(0d0,KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))
        end if
        if (row .GT. viol) viol = row
    end do
END FUNCTION misqp_max_violation


SUBROUTINE ssm_aux_local_misqp (problem1,local_solver_vars)
    IMPLICIT NONE
    TYPE(problem), INTENT(INOUT) :: problem1
    TYPE(local_solver_help_vars), INTENT(INOUT) :: local_solver_vars
    INTEGER, DIMENSION(:), ALLOCATABLE :: N_UPPER, N_LOWER, N_UPPER_AUX, N_LOWER_AUX
    INTEGER, DIMENSION(:), ALLOCATABLE :: CLINF, CUINF   
    INTEGER :: i, j, contador, delete
    CHARACTER(len = 2) :: typesearch
    REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE :: CCUU
    REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE :: CCLL    
    REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: C_INF, C_MINF

    CALL SETINF(C_INF)
    CALL SETMINF(C_MINF)
! SSM_AUX_LOCAL CODE
    IF (ALLOCATED(problem1%CU) ) THEN
        ALLOCATE(CCUU(size(problem1%CU)))
        ALLOCATE(CCLL(size(problem1%CL)))
        CCUU = problem1%CU
        CCLL = problem1%CL
           
        ALLOCATE(N_UPPER(size(problem1%CU)))
        ALLOCATE(N_LOWER(size(problem1%CL)))
        N_UPPER =  (/ (i, i = 1, size(problem1%CU)) /) 
        N_LOWER = N_UPPER
           
        typesearch = "EQ"
        CALL find_in_vector(problem1%CU, C_INF, CUINF, typesearch)  
        if (ALLOCATED(CUINF)) then
            CALL reajust_index(CUINF)
            ALLOCATE(N_UPPER_AUX( SIZE(N_UPPER) - SIZE(CUINF)  ) )
            contador = 1
            DO i=1, SIZE(N_UPPER)
                delete = 0
                DO j=1, SIZE(CUINF)
                    IF (i .EQ. CUINF(j) ) THEN
                        delete = 1
                        EXIT
                    END IF
                END DO
                IF (delete .NE. 1 ) THEN
                    N_UPPER_AUX(contador) = N_UPPER(i)
                    contador = contador + 1
                END IF
            END DO
            CALL MOVE_ALLOC(N_UPPER_AUX, N_UPPER)
            DEALLOCATE(CUINF)
        end if
        
        CALL find_in_vector(problem1%CL, C_MINF, CLINF, typesearch)
        if (ALLOCATED(CLINF)) then
            CALL reajust_index(CLINF)
           ALLOCATE(N_LOWER_AUX( SIZE(N_LOWER) - SIZE(CLINF)  ) )
            contador = 1
            DO i=1, SIZE(N_LOWER)
                delete = 0
                DO j=1, SIZE(CLINF)
                    IF (i .EQ. CLINF(j) ) THEN
                        delete = 1
                        EXIT
                    END IF
                END DO
                IF (delete .NE. 1 ) THEN
                    N_LOWER_AUX(contador) = N_LOWER(i)
                    contador = contador + 1
                END IF
            END DO
            CALL MOVE_ALLOC(N_LOWER_AUX, N_LOWER)     
            DEALLOCATE(CLINF)
        end if     
       
        if ( problem1%neq .GT. 0 ) then
                ! neq+1, not neq. CL/CU carry the equalities in slots 1..neq and
                ! the inequalities after them, and MISQP takes the equalities
                ! separately through me -- so what has to be dropped here is the
                ! first neq entries, not the first neq-1. Starting at neq both
                ! kept an equality in the inequality list and pushed the last
                ! inequality out of an array one element too small for the
                ! slice: a shape mismatch on every constrained MISQP run.
                ALLOCATE(N_UPPER_AUX(size(N_UPPER)-problem1%neq))
                ALLOCATE(N_LOWER_AUX(size(N_LOWER)-problem1%neq))
                N_UPPER_AUX=N_UPPER(problem1%neq+1:size(N_UPPER))
                N_LOWER_AUX=N_LOWER(problem1%neq+1:size(N_LOWER))
                CALL MOVE_ALLOC(N_UPPER_AUX,local_solver_vars%N_UPPER)
                CALL MOVE_ALLOC(N_LOWER_AUX,local_solver_vars%N_LOWER)
        else 
                CALL MOVE_ALLOC(N_UPPER,local_solver_vars%N_UPPER) 
                CALL MOVE_ALLOC(N_LOWER,local_solver_vars%N_LOWER)
        end if
       
        
    END IF    
    
END SUBROUTINE ssm_aux_local_misqp


SUBROUTINE RUN_MISQP( problem1,exp1,opts1,fitnessfunction,acc, x0, fval, nfunc, ifail, g, local_solver_vars, &
                      eval_cap  )
       IMPLICIT NONE
        
       TYPE(problem), INTENT(INOUT) :: problem1
       TYPE(local_solver_help_vars), INTENT(INOUT) :: local_solver_vars    
       TYPE(opts), INTENT(INOUT) :: opts1
       TYPE(C_PTR), INTENT(INOUT) :: exp1
       TYPE(C_FUNPTR), INTENT(INOUT) :: fitnessfunction 
       TYPE(outfuction) :: outfunct

       REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), INTENT(INOUT) :: acc, fval
       REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE, INTENT(INOUT) ::g
       REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)),DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: x0
       INTEGER(C_LONG), INTENT(INOUT) :: nfunc
       INTEGER, INTENT(INOUT) ::ifail
       ! The evaluation cap for THIS local search, from
       ! misqp_effective_eval_cap (localsolver.f90): the user's <evalmax>
       ! raised, if need be, to the floor that fits one finite-difference
       ! gradient. misqp's own budget test below is the one place it is read.
       INTEGER, INTENT(IN) :: eval_cap
       REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)),DIMENSION(:), ALLOCATABLE :: x, x_best, g_best
       ! The best FEASIBLE iterate, kept alongside the best one by
       ! objective value. See misqp_max_violation above for why both are
       ! needed; have_feas is 0 until one is found, and f_feas starts at
       ! HUGE so a single .LT. test covers both the first candidate and
       ! every later improvement -- Fortran does not short-circuit .OR.,
       ! so a flag read inside the condition would not be safe.
       REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)),DIMENSION(:), ALLOCATABLE :: x_feas, g_feas
       INTEGER :: have_feas

       REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE :: U, DF
       REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:,:), ALLOCATABLE :: B, DG
       CHARACTER(len = 2) :: typesearch
       INTEGER :: i,j,delete, contador
       INTEGER :: n, m, me, mme, iprint, ngrad, ncont
       ! The raw constraint vector of the current point, and the map that turns
       ! it into MISQP's rows (misqp_constraint_map).
       REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE :: nlc_raw, row_sign, row_off
       INTEGER, DIMENSION(:), ALLOCATABLE :: row_src
       INTEGER :: nraw, mmax0
              
       ! working arrays
       LOGICAL :: RESOPT
       INTEGER :: MAXIT, MAXPEN, MAXUND, MODE, NONMON, MAXNDE
       REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: accqp
       REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: f_ls, f, f_best, f_feas, viol, tolc
       REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE :: g_ls,x_ls,xl_ls,xu_ls,x_aux
       INTEGER :: lrw, liw, llw
       REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)), DIMENSION(:), ALLOCATABLE :: RW
       LOGICAL, DIMENSION(:), ALLOCATABLE :: LW
       INTEGER, DIMENSION(:), ALLOCATABLE :: IW
       REAL(C_DOUBLE) :: callfitnessfunctionfortranopenmp2
       INTEGER :: exitloop, size_upper, size_lower, ite
       INTEGER :: idp
       INTEGER(C_INT) :: checkcooperativemigrationcriteriacessinner
       INTEGER :: mig, dest, cooperativempitestess
       INTEGER(C_INT) :: getopenmpoption, openmp_pos
       ! Run time budget. misqp used to stop on nfunc .GE. evals_per_iter and
       ! ONLY on the ifail = -1 path: the starting evaluation, the initial
       ! gradient and every ifail = -2 gradient counted their evaluations and
       ! then never looked at the counter, and nothing anywhere looked at the
       ! wall clock. So a local search that entered near the deadline ran a full
       ! finite-difference gradient past it. ls_stop carries the verdict of
       ! lsbudgetstop out of the two gradient helpers as well.
       INTEGER :: ls_stop
       ! Whether anything has ended this local search: the evaluation cap or the
       ! clock. Evaluated into a variable because Fortran does not
       ! short-circuit, and the cap test must not be made at all when there is
       ! no cap (eval_cap = 0, misqp_effective_eval_cap's "no cap" sentinel) --
       ! nfunc .GE. 0 is true on the first evaluation.
       INTEGER :: budget_hit
       INTEGER, EXTERNAL :: lsbudgetstop
       REAL(C_DOUBLE), PARAMETER :: LS_T_SAFETY = 3.0d0
       ! MISQP_DIAG=1 (diagnostics only, stderr, nothing else changes): why the
       ! search ended. ifail_lib is the IFAIL MISQP returned last (0 converged,
       ! > 0 its own failure codes); why_end 0 = MISQP ended it, 1 = the
       ! evaluation cap, 2 = the run's time or a neighbour that could not be
       ! evaluated (ls_stop), 3 = the budget was spent at the start point,
       ! 4 = a cooperative migration.
       INTEGER :: ifail_lib, why_end, diag_len, diag_st
       REAL(KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D)) :: f_start
       CHARACTER(len=8) :: diag_val

       ifail_lib = -99
       why_end = 0
       ncont = misqp_continuous_count(size(x0), problem1%int_var, problem1%bin_var)
       n = problem1%int_var + problem1%bin_var + ncont
     
       if (.not. ALLOCATED(local_solver_vars%N_UPPER)) then
            size_upper = 0
       else 
            size_upper = size(local_solver_vars%N_UPPER)
       end if
       
       if (.not. ALLOCATED(local_solver_vars%N_LOWER)) then 
            size_lower = 0
       else 
            size_lower = size(local_solver_vars%N_LOWER)
       end if
       
       m = size_upper+size_lower+problem1%neq
       me = problem1%neq

       ! The raw constraint vector is NOT MISQP's vector, and it is not even
       ! the same length: fill_nlc (evaluationinterface.c) writes ineq+neq
       ! entries, while m counts one MISQP row per FINITE bound -- a two-sided
       ! constraint is two rows out of one raw entry, one with no finite bound
       ! at all is none. So the evaluation buffer is sized for what the C side
       ! writes (it used to be sized m, which on a problem with an
       ! unconstrained entry is short and was written past) and the MISQP
       ! arrays for m.
       nraw = MAX(m, problem1%ineq + problem1%neq)
       if (nraw .LT. 1) nraw = 1
       CALL misqp_constraint_map(problem1%CL, problem1%CU, local_solver_vars%N_UPPER, &
                                 local_solver_vars%N_LOWER, problem1%neq, row_src, row_sign, row_off)

       ALLOCATE(x(size(x0)))
       x = x0
       
       
! RUN_MISQP
       f_ls = 0
       ALLOCATE(g_ls(m+me+1))
       g_ls(1:(m+me+1))=0
       ALLOCATE(nlc_raw(nraw))
       nlc_raw = REAL(0d0,KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))
       ALLOCATE(g(m))
       ALLOCATE(x_aux(n))
       ALLOCATE(x_best(n))
       ! m, not m+me. g_best mirrors g_ls(1:m), the m rows the map builds; sized
       ! m+me it was being assigned from size-m arrays, a shape mismatch on
       ! every problem with equalities.
       ALLOCATE(g_best(m))  
       ALLOCATE(x_feas(n))
       ALLOCATE(g_feas(m))
       ALLOCATE(x_ls(n+1))
       ALLOCATE(xl_ls(n+1))
       ALLOCATE(xu_ls(n+1))
       ALLOCATE(U (m+n+n) )
       ALLOCATE(B (n+1,n+1)  )
       ALLOCATE(DG (m+problem1%neq+1, n+1) )
       ALLOCATE(DF (n+1) )
       
       x_ls=REAL(0d0,KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))
       xl_ls=REAL(0d0,KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))
       xu_ls=REAL(0d0,KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))
       U=REAL(0d0,KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))
       B=REAL(0d0,KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))
       DG=REAL(0d0,KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))
       DF=REAL(0d0,KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))

       ifail = 0
!   MAXIT :   Maximum number of iterations, where one iteration corresponds to
!             one evaluation of a set of gradients (e.g. 100).       
       maxit= 500
!   MAXPEN :  Maximum number of successive increments of the penalty parameter 
!             without success (e.g. 50).       
       maxpen=50
!   MAXUND :  Maximum number of successive iterations without improvements
!             of the iterate X (e.g. 10). 
       maxund=50
!   MAXNDE :  Maximum number of branch-and-bound steps for solving MIQP.       
       MAXNDE=10000
!   NONMON :  Maximum number of successive iterations, which are to be 
!             considered for the non-monotone trust region algorithm.       
       nonmon=2
       
       mode=0
       accqp = REAL(1d-12,KIND=SELECTED_REAL_KIND(P=PRECISION_D,R=RANGE_D))
       resopt=.TRUE.
       mme=m+me
       ! iprint MUST stay 0, and not only to keep the output quiet.
       ! lib/misqp/gnu/libmisqp.so was compiled by GCC 4.4.7 (its .comment
       ! section says so) and is linked against libgfortran 10: the
       ! st_parameter structs the compiler emits for I/O are a private ABI
       ! between the two, and they no longer match. So EVERY Fortran I/O
       ! statement inside that library aborts the process. Measured on the
       ! login node with the shipped .so: iprint = 2 dies on the library's very
       ! first statement, the OPEN of its report file
       !     At line 213 of file misqp.f (unit = 61)
       !     Fortran runtime error: Bad STATUS parameter in OPEN statement
       ! and the WRITEs it guards die as
       !     At line 234 of file ql.f (unit = 61, file = 'fort.61')
       !     Fortran runtime error: Missing initial left parenthesis in format
       ! which is the crash task 12 of job 9712204 hit. Unit 61 is MISQP's own
       ! report unit, not a stray number. See internal note 2026-09-12-misqp.
       iprint = 0
       ! AND THE WRITEs iprint DOES NOT REACH ARE DROPPED. QL, MISQP's QP solver,
       ! prints its own error messages whatever iprint says, and on NIST hahn1
       ! (both official start points) and kirby2 one of them ended the whole run
       ! with the error above (S3, 2026-10-21). misqpioguard points the library's
       ! own GOT slots of the libgfortran I/O entry points at no-ops, once per
       ! process (src/method_module/misqp_io_guard.c): the library then goes on
       ! along its failure path -- QL's IFAIL, MISQP's -- and this routine returns
       ! the best point it had, as on every other exit. Nothing else's I/O changes.
       CALL misqpioguard()
       nfunc = 0
       ngrad = 0
       ! The same tolerance the eSS itself calls a point feasible with
       ! (opts1%useroptions%tolc, the number call_misqp also hands MISQP as
       ! its accuracy requirement and the one round 6 checked its answers
       ! against).
       tolc = opts1%useroptions%tolc
       have_feas = 0
       f_feas = HUGE(f_feas)
       
       ! EVALUATION
       nfunc = nfunc + 1
       
       idp = 0
       f = callfitnessfunctionfortranopenmp2(fitnessfunction, exp1, x, nlc_raw, idp)
       f_start = f

       ! The starting evaluation. If the budget is already gone here, the whole
       ! ncont-evaluation initial gradient below is skipped: it would be a pure
       ! overrun, since its only consumer is a MISQP step this local search is
       ! no longer going to take.
       ls_stop = lsbudgetstop(exp1, LS_T_SAFETY)

       ! GRADIENT
       ngrad = ngrad + 1
       if (ls_stop .EQ. 0) then
#ifdef OPENMP
       openmp_pos = getopenmpoption(exp1)
       if (openmp_pos .EQ. 1) then
       CALL evaluate_gradient_parallel( problem1, exp1, opts1, x, f,  nlc_raw, ncont, nfunc, m, DF, DG, &
                    local_solver_vars%fobj_mysqp, &
                    local_solver_vars%pass_misqp, problem1%neq, fitnessfunction, ls_stop, row_src, row_sign, nraw  )

       else
       CALL evaluate_gradient( problem1, exp1, opts1, x, f,  nlc_raw, ncont, nfunc, m, DF, DG, &
                    local_solver_vars%fobj_mysqp, &
                    local_solver_vars%pass_misqp, problem1%neq, fitnessfunction, ls_stop, row_src, row_sign, nraw)
       end if
#else
       CALL evaluate_gradient( problem1, exp1, opts1, x, f,  nlc_raw, ncont, nfunc, m, DF, DG, &
                    local_solver_vars%fobj_mysqp, &
                    local_solver_vars%pass_misqp, problem1%neq, fitnessfunction, ls_stop, row_src, row_sign, nraw)
#endif
       end if

       x_best=x
       f_best=f

       f_ls = f
       ! m .GT. 0, not problem1%ineq .GT. 0: the rows are the map's rows, and a
       ! problem with equalities and no inequality has rows too.
       if (m .GT. 0) then
            CALL misqp_map_constraints(nlc_raw, row_src, row_sign, row_off, g_ls)
            g_best = g_ls(1:m)
            ! The starting point is a candidate for the feasible best too.
            viol = misqp_max_violation(g_ls, m, me)
            if (viol .LE. tolc) then
                 have_feas = 1
                 x_feas = x
                 f_feas = f
                 g_feas = g_ls(1:m)
            end if
       end if
     
       x_ls(1:n)= x
       xl_ls(1:n) = problem1%xl
       xu_ls(1:n) = problem1%xu
       exitloop = 0
       ! Budget already gone at the starting point: do not enter the MISQP loop
       ! at all. x_best/f_best, returned below, are that starting point.
       if (ls_stop .NE. 0) exitloop = 1
       if (ls_stop .NE. 0) why_end = 3
       ite = 0

       DO WHILE ( (ifail .LE. 0) .AND. (exitloop .NE. 1))
           if (ifail .EQ. 0) then
                ! The minima the MISQP user's guide states (RW/LRW, IW/LIW,
                ! LW/LLW), with MMAX0 = M + ME + NINT + NBIN + 20. What was here
                ! -- 22*N+11*M+6*ME+2*NONMON+85, NINT+NBIN+16 and a literal 15
                ! -- is short by orders of magnitude: on the dim-4 MINLP
                ! template it hands the library 210/19/15 where its own
                ! contract asks for 32103/60362/192, and the deficit grows with
                ! N, M and MAXNDE. The library never says so (no IFAIL = 6 came
                ! back at any size tried) and on the dim-4 template the iterates
                ! are bit for bit identical either way, so this is not the cause
                ! of anything measured -- it stops us handing a third-party
                ! library less memory than it documents it may write.
                mmax0 = m + me + problem1%int_var + problem1%bin_var + 20
                lrw = 7*n*n/2 + mmax0*n + 105*n + 37*mmax0 + 3*MAXNDE &
                      + 3*m*m/2 + 4*m*n + 500
                liw = 14*n + 6*mmax0 + 6*MAXNDE + 150
                llw = 4*n + mmax0 + 150   
                IF (ALLOCATED( RW )) DEALLOCATE(RW)
                IF (ALLOCATED( IW )) DEALLOCATE(IW)
                IF (ALLOCATED( LW )) DEALLOCATE(LW)                      
                ALLOCATE(RW(lrw))
                ALLOCATE(IW(liw))
                ALLOCATE(LW(llw))
                RW = 0
                IW = 0
                LW = .FALSE.
                                 
           end if
           CALL MISQP(m,me,N,problem1%int_var,problem1%bin_var,x_ls,f_ls,g_ls,df,dg,U,xl_ls,xu_ls,B, &
                     acc,accqp,maxit,maxpen,maxund,resopt, &
                     nonmon,iprint,mode,ifail, &
                     RW,lrw,IW,liw,LW,llw,MAXNDE) 
           ifail_lib = ifail
           
           if (ifail .EQ. -1) then
               ! On the box first: see misqp_clamp_iterate.
               CALL misqp_clamp_iterate(x_ls(1:n), xl_ls(1:n), xu_ls(1:n))
               nfunc = nfunc+1
               x_aux=x_ls(1:n)
               f = callfitnessfunctionfortranopenmp2(fitnessfunction, exp1, x_aux, nlc_raw, 0)
               f_ls = f

               if (m .GT. 0) then
                        ! The constraints of x_ls, the point MISQP asked about,
                        ! in MISQP's rows. Before f3d0713 this handed back the
                        ! constraints of the STARTING point on every ifail = -1,
                        ! so MISQP optimised against a frozen feasible set;
                        ! before the map it handed back the raw vector, so it
                        ! optimised against the wrong set altogether.
                        CALL misqp_map_constraints(nlc_raw, row_src, row_sign, row_off, g_ls)
                        ! HERE, and not at the bottom of the loop with the
                        ! objective-best update: this is the one place where
                        ! f_ls, g_ls and x_ls all describe the same point.
                        ! The evaluation-cap path below restores x_best into
                        ! all three.
                        viol = misqp_max_violation(g_ls, m, me)
                        if (viol .LE. tolc) then
                             if (f_ls .LT. f_feas) then
                                  have_feas = 1
                                  x_feas = x_ls(1:n)
                                  f_feas = f_ls
                                  g_feas = g_ls(1:m)
                             end if
                        end if
               end if
               ! The run wall clock, on the same footing as the evaluation cap
               ! that was already here. Evaluated into ls_stop FIRST and not
               ! folded into the .OR. below, because Fortran does not
               ! short-circuit: inside the condition the guard would be called
               ! or not at the compiler's discretion, and it must be called
               ! exactly once per evaluation.
               ls_stop = lsbudgetstop(exp1, LS_T_SAFETY)
               ! eval_cap, not local_solver_vars%evals_per_iter: the cap
               ! with the dimension-dependent floor under it, so this test
               ! cannot end the search before one finite-difference gradient
               ! fits (task 2.9). eval_cap = 0 is "no evaluation cap" and must
               ! not be compared against nfunc at all, or the first evaluation
               ! would end the search.
               budget_hit = 0
               if (eval_cap .GT. 0) then
                   if (nfunc .GE. eval_cap) budget_hit = 1
               end if
               if (ls_stop .NE. 0) budget_hit = 1
               if (budget_hit .EQ. 1) then
                       ifail=0
                       x_ls(1:n)=x_best
                       f_ls=f_best
                       if (m .GT. 0) g_ls(1:m)=g_best
                       why_end = 1
                       if (ls_stop .NE. 0) why_end = 2
               end if
               if (ls_stop .NE. 0) exitloop = 1
           end if

           if (ifail .EQ. -2) then
               ngrad=ngrad+1
               ! The point the value was taken at (a no-op unless MISQP moved it).
               CALL misqp_clamp_iterate(x_ls(1:n), xl_ls(1:n), xu_ls(1:n))
               x_aux=x_ls(1:n)
               ! nlc_raw is the raw constraint vector of x_ls: MISQP asks for
               ! the gradients AT the iterate it last asked function values
               ! for, so it is the right base for the differences. The old
               ! g_aux = g_ls(1:m) handed the helper MISQP's own rows and then
               ! differenced raw values against them.
#ifdef OPENMP
               CALL evaluate_gradient_parallel( problem1, exp1, opts1, x_aux, f_ls,  nlc_raw,ncont, nfunc, m, DF, DG, &
                    local_solver_vars%fobj_mysqp, local_solver_vars%pass_misqp,problem1%neq, fitnessfunction, ls_stop, &
                    row_src, row_sign, nraw  )
#else
               CALL evaluate_gradient( problem1, exp1, opts1, x_aux, f_ls,  nlc_raw,ncont, nfunc, m, DF, DG, &
                    local_solver_vars%fobj_mysqp, local_solver_vars%pass_misqp,problem1%neq, fitnessfunction, ls_stop, &
                    row_src, row_sign, nraw  )

#endif
               ! The gradient stopped part way through, so DF/DG are half old
               ! and half new: end the local search here rather than let MISQP
               ! take a step on them. x_best/f_best are returned untouched.
               if (ls_stop .NE. 0) exitloop = 1
               if (ls_stop .NE. 0) why_end = 2
           end if
           
        
#ifdef MPI2
           dest = 0
           mig = cooperativempitestess(exp1, dest )
           if (mig .EQ. 1) exitloop = 1
           if (mig .EQ. 1) why_end = 4
#endif

           if (ifail .GE. 0) exitloop = 1
           ite = ite + 1

           if (f_ls .LT. f_best) then
                 x_best=x_ls(1:n)
                 f_best=f_ls
                 if (m .GT. 0) g_best=g_ls(1:m)
           end if
       END DO
       ! Once per process: the library tried to print and the guard dropped it.
       CALL misqpioreport()
       ! MISQP_DIAG=1: one line per search, on stderr (see the declarations).
       CALL GET_ENVIRONMENT_VARIABLE("MISQP_DIAG", diag_val, diag_len, diag_st)
       if (diag_st .EQ. 0) then
           if ((diag_len .GT. 0) .AND. (diag_val(1:1) .NE. '0')) then
               WRITE (0, '(A,I0,A,I0,A,ES17.9,A,ES17.9,A,I0,A,I0)') '[misqp] ifail=', ifail_lib, ' why=', why_end, &
                   ' f0=', f_start, ' fbest=', f_best, ' nfunc=', nfunc, ' iter=', ite
               CALL flush(0)
           end if
       end if

       ! RETURN THE BEST POINT, NOT THE LAST ITERATE. x_best/f_best/g_best were
       ! already being maintained a few lines up -- the tracking was there, it
       ! simply was not used. x_ls is wherever the loop happened to stop, which
       ! after a cooperative migration signal (exitloop from
       ! cooperativempitestess) or an ifail bail-out can be worse than the best
       ! point MISQP evaluated. A local search must never hand back something
       ! worse than the best it saw; same rule already applied to NL2SOL in
       ! 053b5fa.
       !
       ! AND THE BEST FEASIBLE ONE WHENEVER THERE IS ONE. x_best is the best
       ! by objective value, which on a constrained problem prefers the point
       ! that breaks a constraint -- see misqp_max_violation. The objective
       ! best is the fallback, not the answer: it is returned only when no
       ! iterate of this local search was feasible at all, which is the whole
       ! of the old behaviour and is what an infeasible start still gets.
       if (have_feas .EQ. 1) then
            x0=x_feas
            fval=f_feas
            ! In MISQP's rows, i.e. >= 0 is feasible. call_misqp's feasibility
            ! test reads it that way.
            if (m .GT. 0) g=g_feas
       else
            x0=x_best
            fval=f_best
            if (m .GT. 0) g=g_best
       end if
       
       
       
       IF (ALLOCATED(U) ) DEALLOCATE(U)
       IF (ALLOCATED(B) ) DEALLOCATE(B)
       IF (ALLOCATED(DG) ) DEALLOCATE(DG)
       IF (ALLOCATED(DF) ) DEALLOCATE(DF)
       IF (ALLOCATED(g_ls) ) DEALLOCATE(g_ls)
       IF (ALLOCATED(x_ls) ) DEALLOCATE(x_ls)
       IF (ALLOCATED(g_best) ) DEALLOCATE(g_best)
       IF (ALLOCATED(x_best) ) DEALLOCATE(x_best)
       IF (ALLOCATED(g_feas) ) DEALLOCATE(g_feas)
       IF (ALLOCATED(x_feas) ) DEALLOCATE(x_feas)
       IF (ALLOCATED(xl_ls)) DEALLOCATE(xl_ls)
       IF (ALLOCATED(xu_ls)) DEALLOCATE(xu_ls)
       IF (ALLOCATED(x)) DEALLOCATE(x)
       IF (ALLOCATED(nlc_raw)) DEALLOCATE(nlc_raw)
       IF (ALLOCATED(row_src)) DEALLOCATE(row_src)
       IF (ALLOCATED(row_sign)) DEALLOCATE(row_sign)
       IF (ALLOCATED(row_off)) DEALLOCATE(row_off)
       IF (ALLOCATED(x_aux)) DEALLOCATE(x_aux)
END SUBROUTINE RUN_MISQP
    
    
    
    
    
END MODULE misqp_interface
