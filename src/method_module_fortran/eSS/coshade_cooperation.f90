! src/method_module_fortran/eSS/coshade_cooperation.f90
! Cooperation by lineage and adaptation of COSHADE.
! The two PURE rules sit outside the MPI2 guard so that the unit tests can
! extract them verbatim (run_all_tests.sh, block 1c); everything that talks
! to the C cooperative layer is inside it, like parallelscattersearchfunctions.
MODULE coshade_cooperation
    USE iso_c_binding
    USE scattersearchtypes
    USE common_functions
    USE coshade_profiles
#ifdef MPI2
    USE scattersearchfunctions
    ! calc_percentage is the shipped one (parallelscattersearchfunctions.f90:594):
    ! the migration logs of every method report the same quantity, and a second
    ! copy of its sign handling would drift from it.
    USE parallelscattersearchfunctions, ONLY: calc_percentage
#endif
    IMPLICIT NONE
    INTEGER, PARAMETER :: COSHADE_RECV_LINEAGE = 1, COSHADE_RECV_WORST = 2, COSHADE_RECV_DISCARD = 3
    INTEGER, PARAMETER :: COSHADE_ADAPT_COPY = 1, COSHADE_ADAPT_FRESH = 2, COSHADE_ADAPT_RANDOM = 3, &
                          COSHADE_ADAPT_REFUSE = 4, COSHADE_ADAPT_SECOND = 5
CONTAINS

! ---------------------------------------------------------------- pure part

! ----------------------------------------------------------------------
! SUBROUTINE coshade_lineage_receive
! The reception rule by lineage. Rows are the columns of refset%x and
! lineage(i) is the id of row i. A candidate carrying id cid replaces the row
! that already holds that id when it beats it; otherwise the worst row, which
! then INHERITS the id (an id the local LPSR shrink has removed never comes
! back any other way); otherwise it is discarded. A tie never replaces: the
! master forwards every accepted point to every other worker, so an equal cost
! is almost always the point this worker itself sent.
! The individual that left is returned in replaced_x for the SHADE external
! archive, exactly as a losing parent is archived.
! ----------------------------------------------------------------------
    SUBROUTINE coshade_lineage_receive(refset, lineage, nconst, cx, cf, cpen, cfpen, cnlc, cid, &
                                       replaced_x, replaced, branch)
        IMPLICIT NONE
        TYPE(Refsettype), INTENT(INOUT) :: refset
        INTEGER, DIMENSION(:), INTENT(INOUT) :: lineage
        INTEGER, INTENT(IN) :: nconst, cid
        REAL(C_DOUBLE), DIMENSION(:), INTENT(IN) :: cx, cnlc
        REAL(C_DOUBLE), INTENT(IN) :: cf, cpen, cfpen
        REAL(C_DOUBLE), DIMENSION(:), INTENT(OUT) :: replaced_x
        INTEGER, INTENT(OUT) :: replaced, branch
        INTEGER :: row, i, worst(1)

        replaced = 0
        branch = COSHADE_RECV_DISCARD
        row = 0
        DO i = 1, SIZE(lineage)
            if (lineage(i) .EQ. cid) then
                row = i
                EXIT
            end if
        END DO
        if (row .GT. 0) then
            if (cfpen .LT. refset%fpen(row)) then
                branch = COSHADE_RECV_LINEAGE
            else
                row = 0
            end if
        end if
        if (row .EQ. 0) then
            worst = MAXLOC(refset%fpen)
            if (cfpen .LT. refset%fpen(worst(1))) then
                row = worst(1)
                branch = COSHADE_RECV_WORST
                lineage(row) = cid
            end if
        end if
        if (row .EQ. 0) RETURN
        replaced_x = refset%x(:, row)
        refset%x(:, row) = cx
        refset%f(row) = cf
        refset%penalty(row) = cpen
        refset%fpen(row) = cfpen
        if (nconst .GT. 0) refset%nlc(:, row) = cnlc(1:nconst)
        if (ALLOCATED(refset%cooperative)) refset%cooperative(row) = 1
        replaced = 1
    END SUBROUTINE coshade_lineage_receive

! ----------------------------------------------------------------------
! SUBROUTINE coshade_adapt_decision
! The master's decision on an adaptation request. The caller
! zeroes score(requester) first -- a worker does not win its own board -- and
! this routine is pure so that the decision can be pinned by a unit test.
!   action 1 copy the best worker's configuration (source)
!   action 2 a fresh draw, because the best already runs the requester's own
!   action 3 a fresh draw, because MAX_ADAPT workers already run the best's
!   action 4 refuse: the adaptation cap is spent (the answer is still sent)
!   action 5 a fresh draw: a worker that has already adapted asks again, and
!            it does NOT return to its origin as saCeSS de-adaptation does
! ----------------------------------------------------------------------
    PURE SUBROUTINE coshade_adapt_decision(requester, nslaves, score, config_id, adapted, counter_adapt, &
                                           max_adapt, action, source)
        IMPLICIT NONE
        INTEGER, INTENT(IN) :: requester, nslaves, counter_adapt, max_adapt
        REAL(C_DOUBLE), DIMENSION(nslaves), INTENT(IN) :: score
        INTEGER, DIMENSION(nslaves), INTENT(IN) :: config_id, adapted
        INTEGER, INTENT(OUT) :: action, source
        INTEGER :: best(1)

        best = MAXLOC(score)
        source = best(1)
        if (adapted(requester) .EQ. 1) then
            action = COSHADE_ADAPT_SECOND
        else if (config_id(source) .EQ. config_id(requester)) then
            action = COSHADE_ADAPT_FRESH
        ! OTHER workers already on the best's configuration: the best itself
        ! is excluded, or with max_adapt = 1 (3 ranks) a copy could never happen.
        else if (COUNT(config_id .EQ. config_id(source)) - 1 .GE. max_adapt) then
            action = COSHADE_ADAPT_RANDOM
        else if (counter_adapt .LE. max_adapt) then
            action = COSHADE_ADAPT_COPY
        else
            action = COSHADE_ADAPT_REFUSE
        end if
    END SUBROUTINE coshade_adapt_decision

! ----------------------------------------------------------------------
! SUBROUTINE coshade_apply_settings
! The configuration is installed and NOTHING is evaluated. The
! population, the external archive and the SHADE success memories survive
! untouched; only the local-search side and the roulette weights move. The
! solver names themselves are read from s by the roulette in coshade.f90.
! ----------------------------------------------------------------------
    SUBROUTINE coshade_apply_settings(s, opts1, local_solver_var)
        IMPLICIT NONE
        TYPE(coshade_settings), INTENT(IN) :: s
        TYPE(opts), INTENT(INOUT) :: opts1
        TYPE(local_solver_help_vars), INTENT(INOUT) :: local_solver_var
        opts1%localoptions%balance = s%balance
        opts1%localoptions%n2 = s%n2
        opts1%localoptions%n1 = s%n1
        local_solver_var%n_critical = s%n2
        local_solver_var%n_minimum = 0
        local_solver_var%evals_per_iter = s%local_max_evals
        local_solver_var%w1 = SHADE_ROULETTE_W_INIT
        local_solver_var%w2 = SHADE_ROULETTE_W_INIT
    END SUBROUTINE coshade_apply_settings

#ifdef MPI2
! ----------------------------------------------------------------- MPI part

! ----------------------------------------------------------------------
! SUBROUTINE coshade_serialize_point
! The payload is sizeser = nvar + nconst + 4 doubles, the first
! sizeser - 1 of them written by the shipped serializerefset on a one-row
! Refsettype and the lineage id last. serializerefset is NOT modified.
! ----------------------------------------------------------------------
    SUBROUTINE coshade_serialize_point(refset, row, lineage_id, nvar, nconst, sizeser, buf)
        IMPLICIT NONE
        TYPE(Refsettype), INTENT(INOUT) :: refset
        INTEGER, INTENT(IN) :: row, lineage_id, nvar, nconst, sizeser
        REAL(C_DOUBLE), DIMENSION(:,:), ALLOCATABLE, INTENT(INOUT) :: buf
        TYPE(Refsettype) :: one
        REAL(C_DOUBLE), DIMENSION(:,:), ALLOCATABLE :: sub
        INTEGER :: rest
        ! sizeser = nvar + nconst + 4 is the caller's arithmetic: if the
        ! constraint block of this population is not nconst rows the payload
        ! silently loses or gains doubles and every field after it shifts.
        if (nconst .GT. 0) then
            if (.NOT. ALLOCATED(refset%nlc)) then
                WRITE(*,*) "ERROR: coshade_serialize_point: nconst =", nconst, " but refset%nlc is not allocated"
                STOP 51
            end if
            if (SIZE(refset%nlc, 1) .NE. nconst) then
                WRITE(*,*) "ERROR: coshade_serialize_point: SIZE(refset%nlc,1) =", SIZE(refset%nlc, 1), &
                        " does not match nconst =", nconst
                STOP 51
            end if
        else if (ALLOCATED(refset%nlc)) then
            if (SIZE(refset%nlc, 1) .GT. 0) then
                WRITE(*,*) "ERROR: coshade_serialize_point: nconst = 0 but refset%nlc has", &
                        SIZE(refset%nlc, 1), " rows"
                STOP 51
            end if
        end if
        ALLOCATE(one%x(nvar, 1), one%f(1), one%fpen(1), one%penalty(1))
        one%x(:, 1) = refset%x(:, row)
        one%f(1) = refset%f(row)
        one%fpen(1) = refset%fpen(row)
        one%penalty(1) = refset%penalty(row)
        if (ALLOCATED(refset%nlc)) then
            ALLOCATE(one%nlc(SIZE(refset%nlc, 1), 1))
            one%nlc(:, 1) = refset%nlc(:, row)
        end if
        ALLOCATE(sub(sizeser - 1, 1))
        rest = 0
        CALL serializerefset(one, nvar, 1, sub, rest)
        buf(1:sizeser - 1, 1) = sub(:, 1)
        buf(sizeser, 1) = REAL(lineage_id, C_DOUBLE)
        DEALLOCATE(sub)
        CALL destroy_refsettype(one)
    END SUBROUTINE coshade_serialize_point

! ----------------------------------------------------------------------
! SUBROUTINE coshade_deserialize_point
! The other half of coshade_serialize_point. single is a one-row Refsettype the caller has
! already allocated with create_refset_empty.
! ----------------------------------------------------------------------
    SUBROUTINE coshade_deserialize_point(buf, nvar, sizeser, single, lineage_id)
        IMPLICIT NONE
        REAL(C_DOUBLE), DIMENSION(:,:), ALLOCATABLE, INTENT(INOUT) :: buf
        INTEGER, INTENT(IN) :: nvar, sizeser
        TYPE(Refsettype), INTENT(INOUT) :: single      ! 1-row, allocated by the caller (create_refset_empty)
        INTEGER, INTENT(OUT) :: lineage_id
        REAL(C_DOUBLE), DIMENSION(:,:), ALLOCATABLE :: sub
        ALLOCATE(sub(sizeser - 1, 1))
        sub(:, 1) = buf(1:sizeser - 1, 1)
        CALL deserializerefset(single, nvar, 1, sub)
        lineage_id = NINT(buf(sizeser, 1))
        DEALLOCATE(sub)
    END SUBROUTINE coshade_deserialize_point

! ----------------------------------------------------------------------
! SUBROUTINE coshade_slave_cooperation
! One cooperation step of a COSHADE worker: take what
! the master has forwarded, apply the lineage rule, then offer this worker's
! own best if it has improved since the last offer. No improvement threshold
! -- the brakes are the master's acceptance test and the one-send-in-flight
! guard of sendbestsolutionslave.
! ----------------------------------------------------------------------
    SUBROUTINE coshade_slave_cooperation(exp1, opts1, problem1, refset, lineage, common_vars, time, fbest, xbest, &
                                         last_sent, init_send, do_receive, replaced_x, replaced, branch, &
                                         recv_counts, leader_flag)
        IMPLICIT NONE
        TYPE(C_PTR), INTENT(INOUT) :: exp1
        TYPE(opts), INTENT(INOUT) :: opts1
        TYPE(problem), INTENT(INOUT) :: problem1
        TYPE(Refsettype), INTENT(INOUT) :: refset
        INTEGER, DIMENSION(:), INTENT(INOUT) :: lineage
        TYPE(algorithm_common_vars), INTENT(INOUT) :: common_vars
        TYPE(time_ess), INTENT(INOUT) :: time
        REAL(C_DOUBLE), DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: fbest, xbest
        REAL(C_DOUBLE), INTENT(INOUT) :: last_sent
        INTEGER, INTENT(INOUT) :: init_send
        LOGICAL, INTENT(IN) :: do_receive
        ! replaced_x and branch are defined only when replaced .EQ. 1.
        REAL(C_DOUBLE), DIMENSION(:), INTENT(OUT) :: replaced_x
        INTEGER, INTENT(OUT) :: replaced, branch
        INTEGER, DIMENSION(3), INTENT(INOUT) :: recv_counts
        ! The leader EVENT flag, rewritten on every reception:
        ! 0 when the point the master just forwarded beat this worker's own
        ! best (somebody else leads the run), 1 when it did not. The caller
        ! initialises it to 1 and coshade_adapt_slave reads it for code 1.
        INTEGER, INTENT(INOUT) :: leader_flag
        REAL(C_DOUBLE), DIMENSION(:,:), ALLOCATABLE :: buf
        TYPE(Refsettype) :: cand
        REAL(C_DOUBLE), DIMENSION(:), ALLOCATABLE :: cnlc
        INTEGER :: flagreturn, cid, k(1)
        REAL(C_DOUBLE) :: cputime3, calctimeMPI

        replaced = 0
        branch = 0
        ! NOTHING TO MIGRATE. The population can be empty -- the run-time
        ! budget guard latches with a zero-length one -- and everything below
        ! indexes it. Nested, not one .AND.: Fortran does not promise to stop
        ! at a false left operand, so SIZE would run on an unallocated
        ! descriptor.
        if (.NOT. ALLOCATED(refset%fpen)) RETURN
        if (SIZE(refset%fpen) .LT. 1) RETURN
        ALLOCATE(buf(common_vars%sizeser, 1))

        if (do_receive) then
            flagreturn = 0
            CALL returnwindowvalueslave(exp1, buf, common_vars%sizeser, flagreturn)
            if (flagreturn .EQ. 1) then
                CALL create_refset_empty(cand, common_vars%nvar, opts1, common_vars%nconst, 1)
                CALL coshade_deserialize_point(buf, common_vars%nvar, common_vars%sizeser, cand, cid)
                cputime3 = calctimeMPI(exp1, time%starttime)
                CALL printreceivedslave(exp1, cand%fpen(1), cputime3)
                ! THE LEADER EVENT, decided BEFORE the adoption below. After
                ! the adoption this worker's best IS the forwarded point, so
                ! any comparison of the two states is true by construction
                ! and could never let code 1 fire; what the rule needs is the
                ! event "the master fed me something better than I had", the
                ! same thing saCeSS records in bks_in_population_flag.
                leader_flag = 1
                if (cand%fpen(1) .LT. fbest(1)) leader_flag = 0
                ALLOCATE(cnlc(MAX(common_vars%nconst, 1)))
                cnlc = 0.0d0
                if (common_vars%nconst .GT. 0) cnlc = cand%nlc(:, 1)
                CALL coshade_lineage_receive(refset, lineage, common_vars%nconst, cand%x(:, 1), cand%f(1), &
                        cand%penalty(1), cand%fpen(1), cnlc, cid, replaced_x, replaced, branch)
                recv_counts(branch) = recv_counts(branch) + 1
                if (replaced .EQ. 1) then
                    common_vars%ncounter_slave_recv_sol = common_vars%ncounter_slave_recv_sol + 1
                end if
                ! The BKS the master forwarded is the best known point of the
                ! whole run whether this population took it or not: the rule is that
                ! BKS_x/f is updated as in saCeSS, which does it outside the
                ! replacement test.
                if (ALLOCATED(common_vars%BKS_f)) then
                    if (cand%fpen(1) .LT. common_vars%BKS_f(1)) then
                        common_vars%BKS_f(1) = cand%fpen(1)
                        if (ALLOCATED(common_vars%BKS_x)) common_vars%BKS_x(:, 1) = cand%x(:, 1)
                    end if
                end if
                if (replaced .EQ. 1) then
                    if (cand%fpen(1) .LT. fbest(1)) then
                        fbest(1) = cand%fpen(1)
                        xbest = cand%x(:, 1)
                    end if
                end if
                ! NO ECHO OF THE MASTER'S OWN POINT. The master forwarded it,
                ! so it already knows it: sending it back would spend a
                ! message and the one send-in-flight slot to tell the master
                ! something the master said first. Lowering last_sent to it
                ! (whether a row took it or not) makes the send test below
                ! fire only for a point that beats what the master has.
                last_sent = MIN(last_sent, cand%fpen(1))
                DEALLOCATE(cnlc)
                CALL destroy_refsettype(cand)
            end if
        end if

        k = MINLOC(refset%fpen)
        if (refset%fpen(k(1)) .LT. last_sent) then
            CALL coshade_serialize_point(refset, k(1), lineage(k(1)), common_vars%nvar, common_vars%nconst, &
                    common_vars%sizeser, buf)
            CALL sendbestsolutionslave(exp1, buf, common_vars%sizeser, init_send)
            cputime3 = calctimeMPI(exp1, time%starttime)
            CALL printfinalsendslavelog(exp1, refset%fpen(k(1)), cputime3)
            last_sent = refset%fpen(k(1))
            common_vars%ncounter_slave_send_sol = common_vars%ncounter_slave_send_sol + 1
        end if
        DEALLOCATE(buf)
    END SUBROUTINE coshade_slave_cooperation

! ----------------------------------------------------------------------
! SUBROUTINE coshade_adapt_slave
! The worker half of the adaptation of COSHADE. The request is
! the saCeSS one (adapt_slave, parallelscattersearchfunctions.f90:274-296):
! code 1 when the master keeps feeding this worker points that BEAT its own
! best (leader_flag = 0, the event coshade_slave_cooperation records), code 3
! when the worker has spent nvar * evals_threshold evaluations without a
! migration.
! The ANSWER goes through coshadecheckadaptsettings, never through
! checkadaptsettings: the two re-post an Irecv of a different length on the
! same tag-155 slot (12 doubles against 9), so a COSHADE rank that called the
! saCeSS one would leave a nine-double receive posted for a twelve-double
! message for the rest of the run.
! ----------------------------------------------------------------------
    SUBROUTINE coshade_adapt_slave(exp1, common_vars, time, s, opts1, local_solver_var, adapted_now, leader_flag, &
                                   adapt_action)
        IMPLICIT NONE
        TYPE(C_PTR), INTENT(INOUT) :: exp1
        TYPE(algorithm_common_vars), INTENT(INOUT) :: common_vars
        TYPE(time_ess), INTENT(INOUT) :: time
        TYPE(coshade_settings), INTENT(INOUT) :: s
        TYPE(opts), INTENT(INOUT) :: opts1
        TYPE(local_solver_help_vars), INTENT(INOUT) :: local_solver_var
        INTEGER, INTENT(OUT) :: adapted_now
        ! The leader event flag kept by coshade_slave_cooperation: 0 iff the
        ! last point the master forwarded beat this worker's own best. The
        ! caller initialises it to 1 (nobody has out-run us yet).
        INTEGER, INTENT(INOUT) :: leader_flag
        ! WHICH decision this worker adopted: 0 when it adopted none on this
        ! step, otherwise the master's action id (1 copy, 2 fresh, 3 random,
        ! 5 second request). It is the `branch` column of the settings
        ! telemetry, and it travels in slot 11 of the settings message.
        INTEGER, INTENT(OUT) :: adapt_action
        INTEGER :: code, mult_num_sendSol, minimum_num_sendSol, adaptflag, accept
        REAL(C_DOUBLE) :: evals_threshold, cputime3, calctimeMPI
        INTEGER(C_LONG) :: threshold_adapt_evals
        REAL(C_DOUBLE), DIMENSION(COSHADE_SETTINGS_LEN) :: buf
        TYPE(coshade_settings) :: snew

        adapted_now = 0
        adapt_action = 0
        CALL setparallelsacessfieldsslaves(exp1, evals_threshold, mult_num_sendSol, minimum_num_sendSol)
        threshold_adapt_evals = INT(REAL(common_vars%nvar) * evals_threshold, KIND=C_LONG)
        ! CODE 1 IS AN EVENT, NOT A STATE. A comparison of this worker's own
        ! best against the BKS is always true once a reception has adopted
        ! the forwarded point, so the state form of this test could never
        ! fire. leader_flag is the event instead: 0 means the master fed this
        ! worker something better than it had, i.e. somebody else leads and
        ! this worker is the one that should change configuration.
        if (common_vars%pending_adaptation .EQ. 0) then
            code = 0
            if ((common_vars%ncounter_slave_recv_sol .GT. (common_vars%ncounter_slave_send_sol * mult_num_sendSol &
                 + minimum_num_sendSol)) .AND. (leader_flag .EQ. 0)) code = 1
            if ((common_vars%nfuneval - common_vars%lastevals) .GT. threshold_adapt_evals) code = 3
            if (code .GT. 0) then
                common_vars%pending_adaptation = 1
                CALL sendslaveadaptsignal(exp1, code)
                cputime3 = calctimeMPI(exp1, time%starttime)
                CALL printadaptationslave(exp1, common_vars%ncounter_slave_recv_sol, &
                        common_vars%ncounter_slave_send_sol, (common_vars%nfuneval - common_vars%lastevals), cputime3)
            end if
        end if
        adaptflag = 0
        CALL coshadecheckadaptsettings(exp1, buf, adaptflag)
        if (adaptflag .EQ. 1) then
            CALL coshade_settings_unpack(buf, snew, accept)
            if (accept .EQ. 1) then
                s = snew
                CALL coshade_apply_settings(s, opts1, local_solver_var)
                common_vars%lastevals = common_vars%nfuneval
                common_vars%ncounter_slave_recv_sol = 0
                common_vars%ncounter_slave_send_sol = 0
                adapted_now = 1
                ! Slot 11 as the master packed it, read AFTER the unpack so
                ! that coshade_settings_unpack stays the reader of a
                ! configuration and of nothing else.
                adapt_action = NINT(buf(11))
                ! NO HYPER-GANTT ROW FROM THIS SIDE. printcoshadeadapt_
                ! (src/output/output.c) already emits one per ADOPTED decision,
                ! carrying the master's action id 1-5; a second row here put a
                ! constant 3 on the same event, so one adoption appeared twice
                ! in hyper_gantt_id<N>.csv under two different codes.
            else
                ! REFUSAL STORM. A refusal leaves every counter where it was,
                ! so the code-3 test (nfuneval - lastevals > threshold) is
                ! still true on the very next step and the worker would ask
                ! again on every step until the cap frees, filling the tag-155
                ! slot for nothing. Restarting the evaluation clock makes it
                ! back off another nvar * evals_threshold evaluations first.
                ! The two counters go too: a refused CODE-1 request would
                ! otherwise still satisfy recv > send*mult + minimum on the
                ! next step and re-ask forever, pinning its score at zero.
                common_vars%lastevals = common_vars%nfuneval
                common_vars%ncounter_slave_recv_sol = 0
                common_vars%ncounter_slave_send_sol = 0
            end if
            common_vars%pending_adaptation = 0
        end if
    END SUBROUTINE coshade_adapt_slave

! ----------------------------------------------------------------------
! SUBROUTINE coshade_master
! Rank 0 of COSHADE. Structured as
! asynchronous_master_acess (parallelscattersearchfunctions.f90:21-234) and
! it differs from it in exactly four places:
!   1. no saCeSS adaptation state (adapt_master/adapt_master_origin/STATE/
!      MAX_ADAPT_DE/MAX_ADAPT_ESS), no threshold_imp, no nrejects feedback
!      and no adaptation_threshold2 halving: a COSHADE configuration is the
!      12-double settings message, not a reference-set geometry;
!   2. the payload is sizeser = nvar + nconst + 4 and it is read with
!      coshade_deserialize_point, which also yields the lineage id;
!   3. acceptance is fpen < BKS_M_f (or < vtr), with no improvement
!      percentage threshold, and the accepted point is written into the
!      master's mirror with the lineage rule;
!   4. the adaptation answer is decided by coshade_adapt_decision and sent as
!      12 doubles with coshadeadaptationsend.
! The mirror (refset + lineage) is the global elite population: the best
! known occupant of every lineage.
! ----------------------------------------------------------------------
    SUBROUTINE coshade_master(exp1, opts1, problem1, refset, lineage, fin, fbest, stopOptimization, sizeser, &
                              nconst, nvar, starttime, ocurrences_send, common_vars, worker_settings, draw_counter)
        IMPLICIT NONE
        TYPE(C_PTR), INTENT(INOUT) :: exp1
        TYPE(opts), INTENT(INOUT) :: opts1
        TYPE(problem), INTENT(INOUT) :: problem1
        TYPE(Refsettype), INTENT(INOUT) :: refset
        INTEGER, DIMENSION(:), INTENT(INOUT) :: lineage
        INTEGER, INTENT(INOUT) :: fin, stopOptimization
        REAL(C_DOUBLE), DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: fbest
        INTEGER, INTENT(IN) :: sizeser, nconst, nvar
        REAL(C_DOUBLE), INTENT(INOUT) :: starttime
        INTEGER, DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: ocurrences_send
        TYPE(algorithm_common_vars), INTENT(INOUT) :: common_vars
        TYPE(coshade_settings), DIMENSION(:), INTENT(INOUT) :: worker_settings
        INTEGER, INTENT(INOUT) :: draw_counter

        INTEGER :: flag, cooperativempitestess, dest, NPROC, i, resultflag, send_solution_to_slaves, checkcandidate
        INTEGER :: init, idsender, first_communication, diffusions, counter_total_msg_recv, nrejects
        REAL(C_DOUBLE) :: cputime3, cputime4, percentage, INF, lasttime, last_send, calctimeMPI
        ! COSHADE has no improvement threshold: the value the shared
        ! logs carry as one is therefore zero, not a live brake.
        REAL(C_DOUBLE) :: log_threshold
        REAL(C_DOUBLE), DIMENSION(:,:), ALLOCATABLE :: serializedata, selectserializedata
        REAL(C_DOUBLE), DIMENSION(:,:), ALLOCATABLE :: BKS_M_x
        REAL(C_DOUBLE), DIMENSION(:), ALLOCATABLE :: BKS_M_f
        TYPE(Refsettype) :: newsol, candidatesol
        INTEGER :: newid, candid, replaced, branch
        REAL(C_DOUBLE), DIMENSION(:), ALLOCATABLE :: replaced_x, cnlc
        REAL(C_DOUBLE), DIMENSION(:), ALLOCATABLE :: slaveComm, slaveScore
        INTEGER, DIMENSION(:), ALLOCATABLE :: adapted, config_ids
        INTEGER :: resultflag_adapt, idslave_to_adapt, accept, MAX_ADAPT, counter_adapt, requester, action, source
        ! The mirror guard and its one-shot warning.
        INTEGER :: mirror_n, mirror_nvar
        LOGICAL :: mirror_ok
        LOGICAL, SAVE :: mirror_warned = .FALSE.
        TYPE(coshade_settings) :: answer
        REAL(C_DOUBLE), DIMENSION(COSHADE_SETTINGS_LEN) :: buf12
        ! The fin code a latched run-time budget guard asks for.
        INTEGER :: fin_latched
        ! The count the master records on its own convergence rows: -1 says
        ! "this rank made no evaluations of its own" (asynchronous_master_acess
        ! does the same, and for the same reason). INTEGER(C_LONG) because
        ! savehdf5point takes a C long.
        INTEGER(C_LONG) :: master_n_eval

        master_n_eval = -1_C_LONG
        init = 0
        CALL setNPROC(exp1, NPROC)
        CALL setdblmax(INF)
        last_send = INF
        log_threshold = 0.0d0
        ALLOCATE(slaveComm(NPROC-1))
        ALLOCATE(slaveScore(NPROC-1))
        ALLOCATE(adapted(NPROC-1))
        ALLOCATE(config_ids(NPROC-1))
        slaveComm = 0d0
        slaveScore = 0d0
        adapted = 0
        config_ids = 0
        counter_adapt = 0
        MAX_ADAPT = FLOOR(REAL(NPROC-1, C_DOUBLE) / 2d0)
        nrejects = 0
        diffusions = 0
        counter_total_msg_recv = 0
        idsender = 1
        candid = 0

        ALLOCATE(selectserializedata(sizeser,1))
        ALLOCATE(BKS_M_x(nvar,1))
        ALLOCATE(BKS_M_f(1))
        ALLOCATE(replaced_x(nvar))
        ALLOCATE(cnlc(MAX(nconst,1)))
        BKS_M_x = 0d0
        BKS_M_f = INF
        cnlc = 0d0
        lasttime = 0d0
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
            ! evaluation from then on, so nfuneval is frozen and nothing the
            ! test below watches can become true again. Set BEFORE the call on
            ! purpose: the C side skips its own tests on a non-zero stop but
            ! still sends the tag-200 stop signal to the other ranks.
            if (fin .LT. 1) then
                if (budget_latched_stop(fin_latched)) fin = fin_latched
            end if
            CALL asynchronousstoppingcriteriaess(exp1, fin, common_vars%nfuneval, BKS_M_f, cputime3, &
                                                 opts1%useroptions%maxtime, stopOptimization)
            CALL create_refset_empty ( newsol, nvar, opts1, nconst, 1 )
            CALL create_refset_empty ( candidatesol, nvar, opts1, nconst, 1 )
            ! INF, NOT BKS_M_f: seeded with the best known cost, the
            ! reception loop below can only ever keep a candidate that
            ! already beats it and the acceptance test further down is then
            ! true by construction. Seeded with INF the loop selects the best
            ! RECEIVED candidate and that test becomes the real 6.3 decision.
            ! x keeps BKS_M_x as the fallback for a sweep that receives
            ! nothing (checkcandidate then stays 0 and nothing reads it).
            candidatesol%fpen = INF
            candidatesol%x = BKS_M_x
            ALLOCATE(serializedata(sizeser,1))
            send_solution_to_slaves = 0
            checkcandidate = 0

! MASTER RECEIVED FROM SLAVES
            if (fin < 1) THEN
                do i = 1, NPROC-1
                    resultflag = 1
                    CALL receivesolutionsmaster(exp1, i, serializedata, sizeser, resultflag)

                    if (resultflag .EQ. 1) then
                        counter_total_msg_recv = counter_total_msg_recv + 1
                        CALL coshade_deserialize_point(serializedata, nvar, sizeser, newsol, newid)
                        if (newsol%fpen(1) .NE. last_send) then
                            cputime3 = calctimeMPI(exp1,starttime)
                            CALL printrecvmasterlog(exp1, newsol%fpen(1), BKS_M_f(1), cputime3, i)
                        end if
                        if ( newsol%fpen(1) .LT. candidatesol%fpen(1) ) then
                            candidatesol = newsol
                            candid = newid
                            checkcandidate = 1
                            idsender = i
                            selectserializedata = serializedata
                        end if
                    end if
                end do
            end if

! MASTER SEND TO SLAVES
            if (checkcandidate .EQ. 1) then
                if (first_communication .EQ. 0) then
                    cputime3 = calctimeMPI(exp1,starttime)
                    CALL calc_percentage( BKS_M_f(1), candidatesol%fpen(1), percentage )
                    if (candidatesol%fpen(1) .NE. last_send) then
                        CALL printcomparenewsolutionmasterlog( exp1, candidatesol%fpen(1), BKS_M_f(1), percentage, &
                                       cputime3, log_threshold )
                    end if
                    ! NO IMPROVEMENT PERCENTAGE. The brakes
                    ! are this test and the one-send-in-flight guard, so a
                    ! candidate that beats the best known point is forwarded
                    ! however small the gain is.
                    if (( candidatesol%fpen(1) .LT. BKS_M_f(1) ) .OR. ( candidatesol%fpen(1) .LT. problem1%vtr(1) )) then
                        send_solution_to_slaves = 1
                    else
                        ! REJECTED, and said so: the best candidate of this
                        ! sweep beats neither the best known point nor vtr,
                        ! so nothing is forwarded. One line per rejection --
                        ! a counter nobody can read is a counter nobody can
                        ! debug, and this is the branch that decides whether
                        ! the cooperation is working at all.
                        nrejects = nrejects + 1
                        WRITE(*,'(A,I0,A,ES14.7,A,ES14.7)') "COSHADE master: rejected worker=", idsender, &
                                " fpen=", candidatesol%fpen(1), " BKS=", BKS_M_f(1)
                    end if
                    last_send = candidatesol%fpen(1)
                else
                    first_communication = 0
                    send_solution_to_slaves = 1
                    percentage = 0.0
                end if
            end if

            if (send_solution_to_slaves .EQ. 1) then
                ! THE MASTER'S MIRROR, by the lineage rule: the
                ! accepted point goes to the row that holds its id, or to the
                ! worst row, which inherits the id. No archive here -- the
                ! master runs no SHADE.
                ! Sizes through locals, not nested ALLOCATED tests inside
                ! the .AND.: Fortran does not promise to stop at a false left
                ! operand, so SIZE must not be reached on an unallocated
                ! descriptor. -1 can match neither SIZE(lineage) nor nvar.
                mirror_n = -1
                mirror_nvar = -1
                if (ALLOCATED(refset%fpen)) mirror_n = SIZE(refset%fpen)
                if (ALLOCATED(refset%x)) mirror_nvar = SIZE(refset%x, 1)
                mirror_ok = (mirror_n .GT. 0) .AND. (mirror_n .EQ. SIZE(lineage)) .AND. (mirror_nvar .EQ. nvar)
                if (mirror_ok) then
                    if (nconst .GT. 0) cnlc = candidatesol%nlc(:,1)
                    CALL coshade_lineage_receive(refset, lineage, nconst, candidatesol%x(:,1), candidatesol%f(1), &
                            candidatesol%penalty(1), candidatesol%fpen(1), cnlc, candid, replaced_x, replaced, branch)
                else if (.NOT. mirror_warned) then
                    ! LOUD ONCE. A mirror Task 7 has not sized like the
                    ! population would otherwise degrade to "no mirror" in
                    ! silence: the master would forward points for the whole
                    ! run while its own elite population stayed empty.
                    mirror_warned = .TRUE.
                    WRITE(*,'(A,I0,A,I0,A,I0,A,I0,A)') "WARNING: COSHADE master: mirror size mismatch (fpen ", &
                            mirror_n, ", lineage ", SIZE(lineage), ", rows of x ", mirror_nvar, " against nvar ", &
                            nvar, "); mirror disabled"
                end if
                ! THE SENDER'S SCORE, as saCeSS: how often it has been the one
                ! to improve the run, weighted by how late it did.
                slaveComm(idsender) = slaveComm(idsender) + 1d0
                slaveScore(idsender) = slaveComm(idsender)*calctimeMPI(exp1,starttime)

                CALL printstatemaster( candidatesol%fpen(1),  cputime3 )
                diffusions = diffusions + 1
                cputime3 = calctimeMPI(exp1,starttime)
                CALL printgant(exp1,cputime3,1)
                ocurrences_send(idsender+1) =  ocurrences_send(idsender+1) + 1
                lasttime = cputime3
                CALL masterupdatesolutionslaves(exp1 , selectserializedata, sizeser, idsender, init)

                cputime4 = calctimeMPI(exp1,starttime)
                cputime3 = cputime4 - cputime3
                CALL printputmasterendlog(exp1 , cputime3, cputime4, candidatesol%fpen(1), idsender)
                CALL printpercentage(exp1, cputime4, candidatesol%fpen(1), percentage )
                ! UPDATE, DOWNWARDS ONLY. The vtr clause of the acceptance
                ! test forwards a point that is below vtr even when it does
                ! not beat the best known one, and a plain assignment would
                ! then RAISE the BKS and re-open the gate for everything in
                ! between. x moves only when f did.
                if (candidatesol%fpen(1) .LT. BKS_M_f(1)) BKS_M_x = candidatesol%x
                BKS_M_f(1) = MIN(BKS_M_f(1), candidatesol%fpen(1))
                ! cputime4, NOT cputime3: four lines up cputime3 stopped being
                ! a wall-clock reading and became the duration of one
                ! migration, which is what printputmasterendlog wants and what
                ! a convergence row must never be stamped with.
                ! master_n_eval, NOT nfuneval: the master evaluates nothing.
                CALL savehdf5point(exp1, candidatesol%fpen(1), candidatesol%x(:,1), nvar, master_n_eval, cputime4)

                cputime3 = calctimeMPI(exp1,starttime)
                CALL printgant(exp1,cputime3,3)
            end if

! ADAPTATION SETTINGS
            resultflag_adapt = 0
            CALL adaptationcheck(exp1, resultflag_adapt, idslave_to_adapt)

            if (resultflag_adapt .GT. 0) then
                requester = idslave_to_adapt + 1
                slaveScore(requester) = 0.0d0
                config_ids = worker_settings(1:NPROC-1)%config_id
                CALL coshade_adapt_decision(requester, NPROC - 1, slaveScore, config_ids, adapted, counter_adapt, &
                                            MAX_ADAPT, action, source)
                accept = 1
                SELECT CASE (action)
                CASE (COSHADE_ADAPT_COPY)
                    answer = worker_settings(source)
                    adapted(requester) = 1
                    counter_adapt = counter_adapt + 1
                CASE (COSHADE_ADAPT_FRESH, COSHADE_ADAPT_RANDOM, COSHADE_ADAPT_SECOND)
                    CALL coshade_draw_settings(exp1, nvar, 0, draw_counter, answer)
                    ! A second request does NOT return the worker to its
                    ! origin: it gets a fresh draw and its adapted flag
                    ! is cleared, so the next request is a first one again.
                    if (action .EQ. COSHADE_ADAPT_SECOND) adapted(requester) = 0
                CASE DEFAULT
                    accept = 0
                    answer = worker_settings(requester)
                END SELECT
                if (accept .EQ. 1) then
                    worker_settings(requester) = answer
                    slaveComm(requester) = 0.0d0
                end if
                CALL coshade_settings_pack(answer, accept, buf12)
                ! SLOT 11, ONE OF THE TWO RESERVED ONES. The worker has to
                ! record WHICH decision it adopted, and the settings message
                ! is the only thing that reaches it. coshade_settings_pack
                ! and _unpack are left alone -- the action is not part of a
                ! configuration, it is how this one arrived -- so it is
                ! written here, after the pack, and read on the worker after
                ! the unpack. Slot 12 is still reserved.
                buf12(11) = REAL(action, C_DOUBLE)
                CALL coshadeadaptationsend(exp1, requester, buf12)
                ! The stdout line is unchanged and is printed by
                ! printcoshadeadapt, which also puts the decision in the
                ! logfile and, when it was accepted, in the hyper-gantt.
                cputime3 = calctimeMPI(exp1, starttime)
                CALL printcoshadeadapt(exp1, requester, source, action, accept, answer%config_id, &
                        answer%profile, answer%solver_a, answer%solver_b, cputime3)
            end if

            CALL destroy_refsettype(newsol)
            CALL destroy_refsettype(candidatesol)
            if (ALLOCATED(serializedata) ) DEALLOCATE(serializedata)

        end do

        ! THE COUNTERS, WHERE THEY CAN BE READ. diffusions, nrejects and
        ! counter_total_msg_recv are the whole picture of what the
        ! cooperation did, and asynchronous_master_acess keeps them to itself.
        WRITE(*,'(A,I0,A,I0,A,I0)') "COSHADE master: received=", counter_total_msg_recv, &
                " forwarded=", diffusions, " rejected=", nrejects

        DEALLOCATE(slaveComm)
        DEALLOCATE(slaveScore)
        DEALLOCATE(adapted)
        DEALLOCATE(config_ids)
        if (ALLOCATED(selectserializedata) ) DEALLOCATE(selectserializedata)
        DEALLOCATE(BKS_M_x)
        DEALLOCATE(BKS_M_f)
        DEALLOCATE(replaced_x)
        DEALLOCATE(cnlc)
    END SUBROUTINE coshade_master

#endif

END MODULE coshade_cooperation
