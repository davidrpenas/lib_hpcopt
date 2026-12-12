/**
 * @file solverinterface.c
 * @author David R. Penas
 * @brief File containing interface functions for load the different solver 
 * implemented in the toolbox.
 */


#include <structure_paralleltestbed.h>
#include <evaluationinterface.h>
#include <ls_budget.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <def_errors.h>

#ifdef MPI2
#include <mpi.h>
#endif

#ifdef OPENMP
#include <omp.h>
#endif

#ifdef MPI2
/* A TAG NO PART OF THE COOPERATION USES. The cooperative layer sends on 100
   (best solution to the master), 150 (master to slave), 155 (adaptation), 200
   (the stopping flag) and 250; the ring on 100; the evaluation counts of
   saCeSS and COSHADE (ls_budget.c) on BUDGET_COUNT_TAG (919). 909 is outside
   all of them. */
#define HPCOPT_DRAIN_TAG 909

/* EMPTIES THE MESSAGE QUEUE AT THE END OF A SOLVE.
 *
 * A cooperative solve ends with every rank cancelling the receives it still
 * has posted (destroyasynchvars_, destroyasynchinitmasterandwindows_ and
 * finalizecooperativestoppingcriteriaess_, all in
 * src/method_module/eSS/parallel_functions_cooperative_eSS.c). Cancelling a
 * receive does NOT consume a message that has already arrived and not been
 * matched, so the last migrations and stopping flags of a solve survive into
 * the next one, where the freshly posted Irecvs match them.
 *
 * FOR BBOB THAT IS INVISIBLE: every function of a suite has the same
 * dimension, so a stale message is exactly the size the next solve expects and
 * is absorbed as if it belonged there (one wrong migration, no error). FOR A
 * FAMILY WHOSE DIMENSION CHANGES IT IS FATAL: the NIST sweep goes 6 (lanczos3)
 * -> 4 (mgh09), the new Irecv is sized for 4 and the stale message carries 6,
 * and MPI_Test reports MPI_ERR_TRUNCATE, which is a fatal error class by
 * default -- the whole job aborts. Measured: the 27-problem sweep died at
 * problem 15 of 27 in exactly that transition.
 *
 * WHY HERE AND NOT IN THE SUITE LOOP. It first landed in the BBOB/NIST sweep
 * loop of src/main_file.c, which is only ONE of the paths that solve twice in
 * a process. Called from the tail of execute_Solver it is inherited by every
 * one of them -- the sweep, a multi-run single problem, and anything a future
 * caller drives -- and the window is the same window: execute_Solver returns
 * only after the method has torn its receives down on every rank, and the next
 * solve posts none until it is called again.
 *
 * WHY IT IS AIRTIGHT AND NOT A "PROBE UNTIL QUIET" HEURISTIC. Probing until
 * nothing is pending would only mean "nothing has arrived YET". Instead each
 * rank sends every other rank a zero-length sentinel and then receives with
 * MPI_ANY_TAG until it has seen the sentinel from every peer. MPI guarantees
 * messages between one pair of processes on one communicator are
 * non-overtaking, so the sentinel from rank A cannot arrive before anything A
 * sent earlier: seeing it proves A's queue to this rank is empty. No message
 * can be left behind and no rank can block, because every rank runs this and
 * every sentinel has a matching receive.
 *
 * MPI_COMM_WORLD ONLY. That is the communicator the whole cooperative layer
 * sends on -- createtopology_ assigns MPI_COMM_WORLD itself for the star
 * topology, which is the only one ever built (src/method_module/parallel_
 * functions.c hard-codes par_st->topology = "star", so the MPI_Cart_create
 * ring branch beside it is dead today). A ring communicator brought back to
 * life would need its own pass here.
 *
 * Anything that is not a sentinel is received into a scratch buffer sized from
 * the envelope and dropped, with its source and tag on stderr: a migration
 * that arrives after its solve has ended has nowhere to go, and silently
 * dropping it is what the cancels already intended. The source and the tag are
 * what say WHICH part of the protocol was still talking -- 100/150/155/250 are
 * migrations, 200 is the stopping flag -- so they are printed and not just
 * counted. The one exception is BUDGET_COUNT_TAG, a rank's evaluation count
 * (ls_budget.c; saCeSS and COSHADE only): one still in flight at the end of a
 * solve is the normal case, and it is dropped silently. */
static void suite_drain_stale_messages(int nproc, int id)
{
    MPI_Request *snd;
    MPI_Status   st;
    char        *scratch = NULL;
    int          scratch_n = 0;
    int          i, k, remaining, count;
    long         dropped = 0;

    if (nproc < 2) return;

    snd = (MPI_Request *) malloc((size_t) (nproc - 1) * sizeof(MPI_Request));
    if (snd == NULL) {
        /* (nproc-1) pointers. If this fails the process is finished anyway,
           and returning would leave the peers -- which are all inside this
           same collective -- waiting for a sentinel that is never sent, i.e.
           a hang instead of an abort. Same rule as the realloc below. */
        fprintf(stderr, "[hpcopt] suite drain: out of memory for %d sentinel "
                        "request(s) on rank %d\n", nproc - 1, id);
        fflush(stderr);
        MPI_Abort(MPI_COMM_WORLD, 1);
    }

    k = 0;
    for (i = 0; i < nproc; i++) {
        if (i == id) continue;
        /* Isend, not Send: with a synchronous eager limit of zero a blocking
           send of the sentinel would wait for a peer that is itself sending. */
        MPI_Isend(NULL, 0, MPI_BYTE, i, HPCOPT_DRAIN_TAG, MPI_COMM_WORLD, &snd[k]);
        k++;
    }

    remaining = nproc - 1;
    while (remaining > 0) {
        MPI_Probe(MPI_ANY_SOURCE, MPI_ANY_TAG, MPI_COMM_WORLD, &st);
        if (st.MPI_TAG == HPCOPT_DRAIN_TAG) {
            MPI_Recv(NULL, 0, MPI_BYTE, st.MPI_SOURCE, HPCOPT_DRAIN_TAG,
                     MPI_COMM_WORLD, MPI_STATUS_IGNORE);
            remaining--;
            continue;
        }
        /* An evaluation count (ls_budget.c; saCeSS and COSHADE only) the solve
           ended before receiving: expected -- a rank sends its count without
           waiting for anybody -- so it is dropped without a line. No other
           method sends on this tag. */
        if (st.MPI_TAG == BUDGET_COUNT_TAG) {
            long count_value;
            MPI_Recv(&count_value, 1, MPI_LONG, st.MPI_SOURCE, BUDGET_COUNT_TAG,
                     MPI_COMM_WORLD, MPI_STATUS_IGNORE);
            continue;
        }
        /* MPI_BYTE: the count is the size on the wire, whatever datatype the
           sender used (strictly a type mismatch, see teardown_drain_tags). */
        count = 0;
        MPI_Get_count(&st, MPI_BYTE, &count);
        if (count < 0) count = 0;
        if (count > scratch_n) {
            char *grown = (char *) realloc(scratch, (size_t) count);
            if (grown == NULL) {
                /* A few KB. If this fails the process is finished anyway, and
                   leaving the loop would hang it instead. */
                fprintf(stderr, "[hpcopt] suite drain: out of memory for a "
                                "%d-byte stale message\n", count);
                fflush(stderr);
                MPI_Abort(MPI_COMM_WORLD, 1);
            }
            scratch   = grown;
            scratch_n = count;
        }
        fprintf(stderr, "[hpcopt] suite drain: rank %d dropped a %d-byte "
                        "message from rank %d with tag %d\n",
                id, count, st.MPI_SOURCE, st.MPI_TAG);
        MPI_Recv(scratch, count, MPI_BYTE, st.MPI_SOURCE, st.MPI_TAG,
                 MPI_COMM_WORLD, MPI_STATUS_IGNORE);
        dropped++;
    }

    MPI_Waitall(nproc - 1, snd, MPI_STATUSES_IGNORE);
    free(snd);
    free(scratch);

    if (dropped > 0) {
        fprintf(stderr, "[hpcopt] suite drain: %ld message(s) left over from "
                        "the previous solve were dropped on rank %d\n",
                dropped, id);
        fflush(stderr);
    }
}
#endif /* MPI2 */
/*
extern "C"{
	int cess_(void *, void*(*function)(double*,void*), void *, long *, double*);
        int acessdist_(void *, void*(*function)(double*,void*), void *, long *, double*);
        int sacess_(void *, void*(*function)(double*,void*), void *, long *, double*);
        int essm_(void *, void*(*function)(double*,void*), void *, long *, double*);
	int hyper_(void *, void*(*function)(double*,void*), void *, long *, double*);
	int sacde_(void *, void*(*function)(double*,void*), void *, long *, double*);
        int sscattersearch_(void *, void*(*function)(double*,void*), void *, long *, double*);
}
*/

int execute_parallel_solver(experiment_total *exp, result_solver *result, long maxfunevals, void*(*function)(double*,void*)) {
    /* Initialised here rather than inside the MPI2 block below: without MPI2
       nothing assigns it and the function returned an uninitialised int. */
    int error = 0;
    int i, idsolver;
    int id;
    int NPROC;    
    id = 0;
    NPROC = exp->execution.NPROC; 
#ifdef MPI2
    id = exp->execution.idp;
    error = 0;
    int benchmark;
    benchmark = 0;
    const char *systemsBiology;

    systemsBiology="systemBiology";
    
#ifdef OPENMP
#pragma omp parallel
        {
        exp[0].par_st->NPROC_OPENMP = omp_get_max_threads();
        }
#endif
    
    

if ((*exp).methodScatterSearch != NULL) {
	
            if  (((*exp).methodScatterSearch->loptions->solver != NULL) &&
                ( strcmp((*exp).methodScatterSearch->loptions->solver, "nl2sol")==0) && 
		(strcmp((*exp).test.bench.type, systemsBiology) != 0)) {
                 printf("WARNING: you are using nl2sol local solver. Remember you need define the residuals in the objective function code.\n\n");
            }

            idsolver = getnumversion(exp);
            if(idsolver == 1 ) {
		if (exp->execution.NPROC > 1) {
#ifdef GNU
	        	error = __modcess_MOD_cess((void *) exp, function, (void *) result, &maxfunevals, &(*exp).test.VTR);
            //error = cess_((void *) exp, function, (void *) result, &maxfunevals, &(*exp).test.VTR);
#elif defined(INTEL)
		        error = modcess_mp_cess_((void *) exp, function, (void *) result, &maxfunevals, &(*exp).test.VTR);
#endif
		} else {
			/* exit(0) after a perror made SLURM report the run as successful: the
             * message went to the screen and the pipeline carried on as if
             * nothing had happened. The exit code must match the error. */
			perror(error40); 
			exit(40);
		}
            }      
            else if(idsolver == 2 ) {
                /* Same guard as CeSS and saCeSS: aCeSS_dist is a cooperative
                   method and a single rank has nobody to cooperate with. */
                if (exp->execution.NPROC > 1) {
#ifdef GNU
	            error = __modacessdist_MOD_acessdist((void *) exp, function, (void *) result, &maxfunevals, &(*exp).test.VTR);
            //error = acessdist_((void *) exp, function, (void *) result, &maxfunevals, &(*exp).test.VTR);
#elif defined(INTEL)
	            error = modacessdist_mp_acessdist_((void *) exp,  function, (void *) result, &maxfunevals, &(*exp).test.VTR);
#endif
                } else {
                        perror(error39);
                        exit(39);
                }
            }
            else if(idsolver == 3 ) {

		if (exp->execution.NPROC > 1) {                
#ifdef GNU
			    error = __modsacess_MOD_sacess((void *) exp, function, (void *) result, &maxfunevals, &(*exp).test.VTR);
	    //error = sacess_((void *) exp, function, (void *) result, &maxfunevals, &(*exp).test.VTR);
#elif defined(INTEL)
		            error = modsacess_mp_sacess_((void *) exp, function, (void *) result, &maxfunevals, &(*exp).test.VTR);
#endif
		} else {
			perror(error39);
			exit(39);
		}

            }         
            else if(idsolver == 4 ) {
                /* eSSm migrates no solutions but still shares the stopping signal
                   and gathers the results, so it too needs more than one rank. */
                if (exp->execution.NPROC > 1) {
#ifdef GNU
        	    error = __modessm_MOD_essm((void *) exp,  function, (void *) result, &maxfunevals, &(*exp).test.VTR);
            //error = essm_((void *) exp,  function, (void *) result, &maxfunevals, &(*exp).test.VTR);
#elif defined(INTEL)
            	    error = modessm_mp_essm_((void *) exp,  function, (void *) result, &maxfunevals, &(*exp).test.VTR);
#endif
                } else {
                        perror(error39);
                        exit(39);
                }
            }
            else if(idsolver == 5 ) {
                if (exp->execution.NPROC > 1) {
#ifdef GNU
                    error = __modhyper_MOD_hyper((void *) exp, function, (void *) result, &maxfunevals, &(*exp).test.VTR);
		    //error = hyper_((void *) exp, function, (void *) result, &maxfunevals, &(*exp).test.VTR);
#elif defined(INTEL)
                    error = modhyper_mp_hyper_((void *) exp, function, (void *) result, &maxfunevals, &(*exp).test.VTR);
#endif
                } else {
                        perror(error39);
                        exit(39);
                }

            }
            else if(idsolver == 6 ) {
                if (exp->execution.NPROC > 1) {
#ifdef GNU
                    error = __modsacde_MOD_sacde((void *) exp, function, (void *) result, &maxfunevals, &(*exp).test.VTR);
		    //error = sacde_((void *) exp, function, (void *) result, &maxfunevals, &(*exp).test.VTR);
#elif defined(INTEL)
                    error = modsacde_mp_sacde_((void *) exp, function, (void *) result, &maxfunevals, &(*exp).test.VTR);
#endif
                } else {
                        perror(error39);
                        exit(39);
                }

            }
            else if(idsolver == 8)  {
                if (exp->execution.NPROC > 1) {
#ifdef GNU
                    printf("__modcoshade_MOD_coshade\n");
                    error = __modcoshade_MOD_coshade((void *) exp, function, (void *) result, &maxfunevals, &(*exp).test.VTR);
#elif defined(INTEL)
                    error = modcoshade_mp_coshade_((void *) exp, function, (void *) result, &maxfunevals, &(*exp).test.VTR);
#endif
                } else {
                          perror(error39);
                          exit(39);
                }
           }

    }


#endif
    return error;
}

int execute_serial_solver(experiment_total *exp, result_solver *result, long maxfunevals,  void*(*function)(double*,void*)) {
    int error, idsolver;
    error = 0;

    idsolver = getnumversion(exp);

    if (idsolver == 0) {
	    if ((*exp).methodScatterSearch != NULL) {
#ifdef GNU
	            error = __scattersearch_MOD_sscattersearch((void *) exp,  function, (void *) result, &maxfunevals, &(*exp).test.VTR);
	            //error = sscattersearch_((void *) exp,  function, (void *) result, &maxfunevals, &(*exp).test.VTR);
#elif defined(INTEL)
	            error = scattersearch_mp_sscattersearch_((void *) exp,  function, (void *) result, &maxfunevals, &(*exp).test.VTR);
#endif
	    }
    }
    else if (idsolver == 7) {
            if ((*exp).methodScatterSearch != NULL) {
#ifdef GNU
                    error = __modshade_MOD_shade((void *) exp,  function, (void *) result, &maxfunevals, &(*exp).test.VTR);
                    //error = sscattersearch_((void *) exp,  function, (void *) result, &maxfunevals, &(*exp).test.VTR);
#elif defined(INTEL)
                    error = modshade_mp_shade_((void *) exp,  function, (void *) result, &maxfunevals, &(*exp).test.VTR);
#endif
            }

    }
    return error;
}


 // execute solver
int  execute_Solver(experiment_total *exp1, result_solver *result, void*(*function)(double*,void*)){
    int isparallel;
    int error;
    long maxfunevals;
    const char *systemsBiology;
    systemsBiology="systemBiology";


    if  (((*exp1).methodScatterSearch->loptions->solver != NULL) &&
        ( strcmp((*exp1).methodScatterSearch->loptions->solver, "nl2sol")==0) &&
                (strcmp((*exp1).test.bench.type, systemsBiology) != 0)) {
	printf("WARNING: you are using nl2sol local solver. Remember you need define the residuals in the objective function code.\n\n");
    }
    
    maxfunevals = (long) (*exp1).test.max_eval;
    if (is_parallel(*exp1)) isparallel = 1;
    else isparallel = 0;    
    /* Every method reaches the solver through here, so this is where the run's
     * clock starts. The MPI ones overwrite it a moment later with their own
     * reading and nothing changes for them; the sequential ones never wrote it
     * and were left measuring against uninitialised memory. Marking it per call
     * also re-marks it for each repetition of a multi-run BBOB sweep. */
    ls_budget_mark_start(exp1);
    /* And the deadline an evaluation in progress is held to, for the length of
     * the method: <maxtime> from that mark (ls_budget_deadline_passed). */
    ls_budget_deadline_arm(exp1);

    if (isparallel == 1) {
        error = execute_parallel_solver(exp1, result, maxfunevals, function);
    } else {
        error = execute_serial_solver(exp1, result,maxfunevals, function);
    }
    ls_budget_deadline_disarm();
#ifdef MPI2
    /* THE ONE WINDOW IN WHICH THE QUEUE CAN BE EMPTIED: the method has
       returned, so every rank has cancelled its receives, and the next solve
       has posted none. Guarded on is_parallel AND NPROC > 1 because the drain
       is collective over MPI_COMM_WORLD -- a sequential method under mpirun
       -np 1 has nobody to exchange sentinels with, and a sequential method
       under -np N never entered execute_parallel_solver on any rank, so no
       rank would reach this call to match another's sentinel. */
    if (isparallel == 1 && exp1->execution.NPROC > 1) {
        /* The barrier is part of the window and not decoration. Without it a
           rank that finished first would start draining while a peer is still
           inside the method, and the sentinel -- which nothing in the
           cooperative layer receives, every one of its receives naming a
           specific tag -- would sit in that peer's queue until the peer
           reached its own drain, where it is matched correctly but where the
           messages the peer sent AFTER it were no longer covered by the
           non-overtaking argument. The barrier is what makes "every rank has
           stopped sending" true before the first sentinel goes out. It is the
           ordering the suite loop had when the drain lived there. */
        MPI_Barrier(MPI_COMM_WORLD);
        suite_drain_stale_messages(exp1->execution.NPROC, exp1->execution.idp);
        /* The drain has received every evaluation count still in flight, so
           every send request of ls_budget.c is matched: wait them, and no
           request outlives the solve. A no-op unless the solve was saCeSS's
           or COSHADE's with the count exchange armed. */
        budget_count_end_solve();
    }
#endif
    return error;
}

