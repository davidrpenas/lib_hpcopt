/**
 * @file parallel_functions_cooperative_eSS.c
 * @author David R. Penas
 * @brief File containing specific function for the parallelization of the eSS.
 */


#ifdef MPI2

#include <math.h>
#include <structure_paralleltestbed.h>
#include <parallel_functions.h>
#include <mpi.h>
#include <string.h>
#include "output.h"
#include "common_solver_operations.h"
#include <float.h>
#include <stdio.h>
#include <ls_budget.h>

/* Diffusion rounds masterupdatesolutionslaves_ skipped because the previous
 * update to that slave was still in flight. Reported by
 * destroyasynchinitmasterandwindows_ so the campaign logs show how often the
 * master had to skip a busy slave. */
static long masterupdate_skipped_rounds = 0;

/* TEARDOWN WITHOUT A BLOCKING WAIT.
 *
 * Every asynchronous channel of this file is ONE posted Irecv per peer and
 * tag, re-posted only when its owner tests it from inside the search loop.
 * Once a rank has left that loop the slot can be full -- a message that
 * arrived after the last test -- and the next message from the same peer has
 * nothing to match. Below the transport's eager limit that is harmless: the
 * sender's Isend completes on its own and the leftover is dropped later by
 * suite_drain_stale_messages (solversinterface.c). Above it the send is a
 * RENDEZVOUS, which completes only when the receiver matches it, and the old
 * teardown -- MPI_Wait on the own sends, then MPI_Barrier -- deadlocked for
 * good: the sender sat in MPI_Wait while the receiver sat in the barrier (or
 * each waited for the other's send). With OpenMPI 4.1.1 + UCX 1.11.2 on
 * FinisTerrae III the eager limit is 8 252 bytes intra-node (measured), so a
 * problem with nvar + nconst above ~1028 is exposed: BioPreDyn B1 (nvar 1759)
 * sends 14 104 bytes per migration; every other shipped problem stays eager.
 *
 * So the destructors never block any more. A rank completes its own sends by
 * POLLING them while it receives and drops whatever the peers still have in
 * flight to it on the cooperation tags, then enters a NON-BLOCKING barrier and
 * keeps doing the same until every rank is in. When the barrier completes,
 * every rank's sends have completed, so the posted receives can be cancelled
 * afterwards exactly as before.
 *
 * Only messages that no posted receive can take are dropped here: MPI matches
 * an arriving message against the posted receives first, and MPI_Iprobe only
 * ever sees the unmatched ones. Those messages were dropped before as well, by
 * the suite drain, whenever they were small enough to be eager; the one change
 * is that a large one no longer hangs the job. */
static char *teardown_scratch = NULL;
static int   teardown_scratch_n = 0;
static long  teardown_dropped = 0;        /* messages dropped by this teardown */
static long  teardown_dropped_bytes = 0;  /* and their bytes, for the report */
static long  sends_skipped_after_stop = 0; /* sendbestsolutionslave_, this solve */

/* Receives and drops every message on one of `tags` that has reached this rank
 * with no posted receive left to take it. */
static void teardown_drain_tags(const int *tags, int ntags)
{
    MPI_Status st;
    int t, flag, count;

    for (t = 0; t < ntags; t++) {
        for (;;) {
            flag = 0;
            MPI_Iprobe(MPI_ANY_SOURCE, tags[t], MPI_COMM_WORLD, &flag, &st);
            if (!flag) break;
            /* MPI_BYTE, as in suite_drain_stale_messages: the size on the
               wire whatever the sender's datatype (doubles on 100 and 150,
               an int or doubles on 155). By the standard that is a type
               mismatch (MPI-3.1 3.3.1: only MPI_PACKED is exempt), and an
               MPI checker such as Intel MPI's -check_mpi reports it; OpenMPI
               and MPICH do not check types on a homogeneous cluster, and the
               data is dropped unread. */
            count = 0;
            MPI_Get_count(&st, MPI_BYTE, &count);
            if (count < 0) count = 0;
            if (count > teardown_scratch_n) {
                char *grown = (char *) realloc(teardown_scratch, (size_t) count);
                if (grown == NULL) {
                    /* Returning would leave the sender waiting forever. */
                    fprintf(stderr, "[hpcopt] teardown: out of memory for a "
                                    "%d-byte message\n", count);
                    fflush(stderr);
                    MPI_Abort(MPI_COMM_WORLD, 1);
                }
                teardown_scratch = grown;
                teardown_scratch_n = count;
            }
            MPI_Recv(teardown_scratch, count, MPI_BYTE, st.MPI_SOURCE, tags[t],
                     MPI_COMM_WORLD, MPI_STATUS_IGNORE);
            teardown_dropped++;
            teardown_dropped_bytes += count;
        }
    }
}

/* Completes the send *r, draining `tags` while it is pending. Returns 1 when
 * it was still pending on entry, 0 otherwise (only for the report). */
static int teardown_wait_draining(MPI_Request *r, const int *tags, int ntags)
{
    int done = 0;

    if (*r == MPI_REQUEST_NULL) return 0;
    MPI_Test(r, &done, MPI_STATUS_IGNORE);
    if (done) return 0;
    while (!done) {
        teardown_drain_tags(tags, ntags);
        MPI_Test(r, &done, MPI_STATUS_IGNORE);
    }
    return 1;
}

/* The barrier of the teardown, non-blocking and drained: a rank that is
 * already in it still matches what the late ranks are sending it, which a
 * blocking MPI_Barrier cannot do. */
static void teardown_barrier_draining(const int *tags, int ntags)
{
    MPI_Request barrier;
    int done = 0;

    MPI_Ibarrier(MPI_COMM_WORLD, &barrier);
    for (;;) {
        MPI_Test(&barrier, &done, MPI_STATUS_IGNORE);
        if (done) break;
        teardown_drain_tags(tags, ntags);
    }
}

/* One line per rank and solve, and only when the teardown had something to
 * do: the campaign logs then show how often a send was still in flight, i.e.
 * how often the old code was one rendezvous away from a deadlock. */
static void teardown_finish(int idp, int pending)
{
    if (pending > 0 || teardown_dropped > 0 || sends_skipped_after_stop > 0) {
        fprintf(stderr, "[hpcopt] teardown: rank %d: %d own send(s) still in flight, "
                        "%ld late cooperation message(s) received and dropped (%ld bytes), "
                        "%ld send(s) skipped after the stop\n",
                idp, pending, teardown_dropped, teardown_dropped_bytes, sends_skipped_after_stop);
        fflush(stderr);
    }
    sends_skipped_after_stop = 0;
    free(teardown_scratch);
    teardown_scratch = NULL;
    teardown_scratch_n = 0;
    teardown_dropped = 0;
    teardown_dropped_bytes = 0;
}

/* 1 once this rank knows the solve is over: it sent the stop itself
 * (st_sent, asynchronousstoppingcriteriaess_) or a stop from another rank has
 * arrived on one of the tag-200 receives of initcooperativestoppingcriteriaess_
 * (one per rank, its own included and never matched). Every rank that leaves
 * its loop has sent that stop to all the others first, the master included, so
 * a worker waiting on a master that has left is told so. MPI_Request_get_status
 * does not free the request, so the stop test of the loop still sees it; a
 * request already completed and freed there is MPI_REQUEST_NULL, for which it
 * reports completion too. */
static int cooperation_stop_known(experiment_total *exp1)
{
    int i, flag;

    if (exp1[0].execution.st_sent != 0) return 1;
    if (exp1[0].execution.request_recept == NULL) return 0;
    for (i = 0; i < exp1[0].execution.NPROC; i++) {
        if (i == exp1[0].execution.idp) continue;
        flag = 0;
        MPI_Request_get_status(exp1[0].execution.request_recept[i], &flag, MPI_STATUS_IGNORE);
        if (flag) return 1;
    }
    return 0;
}

// Function in which each node sends the selected solution TO THE RING 
void sendbestsolutiondist_( void *exp1_, double *serializedata, int *sizeser, int *init ) {
   experiment_total *exp1;
   exp1 = (experiment_total *) exp1_;
   int i, flag;
   MPI_Status status;

// Send to the previous one in the ring
   flag=0;
   if (*init >= 2) {
         MPI_Test( &(exp1[0].execution.sendrequestmaster[0]) , &flag, MPI_STATUS_IGNORE);
   } else {
         flag = 1;
         *init = *init + 1;
   }
 
   if (flag == 1) {
      	memmove(exp1[0].execution.sendbuffermaster[0], serializedata, (*sizeser)*sizeof(double));
	if(exp1[0].execution.idp>0)
         	MPI_Isend( exp1[0].execution.sendbuffermaster[0], *sizeser, MPI_DOUBLE,exp1[0].execution.idp-1, 100, 
			MPI_COMM_WORLD, &(exp1[0].execution.sendrequestmaster[0]));
	else
 		MPI_Isend( exp1[0].execution.sendbuffermaster[0], *sizeser, MPI_DOUBLE,exp1[0].execution.NPROC-1, 100, 
 				MPI_COMM_WORLD, &(exp1[0].execution.sendrequestmaster[0]));


   }   
   
// Send to the next one in the ring
   flag=0;
   if (*init >= 2) {
               MPI_Test( &(exp1[0].execution.sendrequestmaster[1]) , &flag, MPI_STATUS_IGNORE);
   } else {
        flag = 1;
        *init = *init + 1;
   }

   if (flag == 1) {
        memmove( exp1[0].execution.sendbuffermaster[1], serializedata, (*sizeser)*sizeof(double));
	if(exp1[0].execution.idp<(exp1[0].execution.NPROC-1))
          	MPI_Isend(exp1[0].execution.sendbuffermaster[1], *sizeser, MPI_DOUBLE,exp1[0].execution.idp+1, 100, 
 				MPI_COMM_WORLD, &(exp1[0].execution.sendrequestmaster[1]));
	else
 		MPI_Isend(exp1[0].execution.sendbuffermaster[1], *sizeser, MPI_DOUBLE,0, 100, 
 				MPI_COMM_WORLD, &(exp1[0].execution.sendrequestmaster[1]));

   }


}

 // Function in which each node checks whether solutions were broadcast to it.
void returnwindowvaluesdist_(void *exp1_, double *serializedata, int *sizeser, int *returnflag, int *idsent ) {
    experiment_total *exp1;
    exp1 = (experiment_total *) exp1_;
    int flag;
    MPI_Status status;
    int i, id, size, idproc;
    double auxSOLUTION;
    

    auxSOLUTION = DBL_MAX;
    flag = 1;
    *returnflag = 0;
    size = 2;
 
    while (flag != 0) {
       flag = 0;
       id = -1;
       // check whether either of the two (the previous or the next one in the ring) has sent
       MPI_Testany( size, &(exp1[0].execution.receptionrequestmaster[0]) ,&id,&flag,MPI_STATUS_IGNORE);
 
       if (flag == 1) {
          
          if ( id == 0 ) {
		if ( exp1[0].execution.idp == 0 ) idproc = exp1[0].execution.NPROC-1;
                else idproc = exp1[0].execution.idp-1;
	  } else {
                if ( exp1[0].execution.idp == (exp1[0].execution.NPROC-1) ) idproc = 0;
                else idproc = exp1[0].execution.idp+1;
 	  }

          if ( exp1[0].execution.receptionbuffermaster[id][*sizeser-1] < auxSOLUTION  ) {
              auxSOLUTION = exp1[0].execution.receptionbuffermaster[id][*sizeser-1];
 	      memmove( serializedata, exp1[0].execution.receptionbuffermaster[id] , (*sizeser)*sizeof(double));
              *returnflag = 1;
              *idsent = idproc;
          } 
          else {
              if (id == 1)   
 	      printdescartsolution_(exp1, &(exp1[0].execution.receptionbuffermaster[id][*sizeser-1]), &idproc);
          }
          MPI_Irecv(exp1[0].execution.receptionbuffermaster[id],*sizeser,MPI_DOUBLE,idproc, 100,MPI_COMM_WORLD,
                                                                     &(exp1[0].execution.receptionrequestmaster[id]));
       }
   }

}


// Initialise the Request variables and Buffers the distributed, masterless version of aCeSS needs
void asynchinitasynchronousvars_(void *exp1_, int *sizeser ) {
	 experiment_total *exp1;
	 exp1 = (experiment_total *) exp1_;
	 int i;

 // Only the previous and the next one in the ring are talked to
	 exp1[0].execution.receptionbuffermaster = (double **) malloc(2* sizeof (double *));
	 exp1[0].execution.sendbuffermaster = (double **) malloc(2* sizeof (double *));
	 exp1[0].execution.receptionrequestmaster = (MPI_Request *) malloc(2 * sizeof (MPI_Request));
	 exp1[0].execution.sendrequestmaster = (MPI_Request *) malloc(2 * sizeof (MPI_Request));

 // D-C: a request slot that was never used must still be safe to wait on in the destructor.
	 for (i = 0; i < 2; i++) {
	     exp1[0].execution.receptionrequestmaster[i] = MPI_REQUEST_NULL;
	     exp1[0].execution.sendrequestmaster[i] = MPI_REQUEST_NULL;
	 }
 
 // there are only two to talk to
         exp1[0].execution.receptionbuffermaster[0] = (double *) malloc(*sizeser *sizeof(double));
         exp1[0].execution.receptionbuffermaster[1] = (double *) malloc(*sizeser * sizeof(double));
         exp1[0].execution.sendbuffermaster[0] = (double *) malloc(*sizeser *sizeof(double));
         exp1[0].execution.sendbuffermaster[1] = (double *) malloc(*sizeser *sizeof(double));     

 	 if(exp1[0].execution.idp>0)
      	     MPI_Irecv(exp1[0].execution.receptionbuffermaster[0], *sizeser, MPI_DOUBLE,exp1[0].execution.idp-1,
                        100,MPI_COMM_WORLD, &(exp1[0].execution.receptionrequestmaster[0]));
         else
 	     MPI_Irecv(exp1[0].execution.receptionbuffermaster[0], *sizeser, MPI_DOUBLE,exp1[0].execution.NPROC-1,
            		100,MPI_COMM_WORLD, &(exp1[0].execution.receptionrequestmaster[0]));
	

	 if(exp1[0].execution.idp<(exp1[0].execution.NPROC-1))
      	     MPI_Irecv(exp1[0].execution.receptionbuffermaster[1], *sizeser, MPI_DOUBLE,exp1[0].execution.idp+1,
             		100,MPI_COMM_WORLD, &(exp1[0].execution.receptionrequestmaster[1]));
	 else
 	     MPI_Irecv(exp1[0].execution.receptionbuffermaster[1], *sizeser, MPI_DOUBLE,0,
                        100,MPI_COMM_WORLD, &(exp1[0].execution.receptionrequestmaster[1]));



}
	
void destroyasynchvars_(void *exp1_) {
    experiment_total *exp1;
    exp1 = (experiment_total *) exp1_;
    int i;

    /* D-C. The two ring Isends of sendbestsolutiondist_ are only MPI_Test'ed,
     * so the last migration of the solve is normally still in flight here, and
     * the ring Irecvs are always posted. Freeing the buffers underneath either
     * of them lets the transport write into freed memory.
     *
     * Order matters: complete our own sends FIRST, then a barrier, and only
     * then cancel and free. A posted receive is not enough for a rendezvous
     * send to find its match -- the neighbour's one ring slot may already hold
     * an untested message -- so both the wait and the barrier keep draining
     * tag 100 (see TEARDOWN WITHOUT A BLOCKING WAIT at the top of the file). */
    {
        static const int ring_tags[1] = {100};
        int pending = 0;

        for (i = 0; i < 2; i++)
            pending += teardown_wait_draining(&exp1[0].execution.sendrequestmaster[i], ring_tags, 1);
        /* collective: every rank must reach this */
        teardown_barrier_draining(ring_tags, 1);
        teardown_finish(exp1[0].execution.idp, pending);
    }

    for (i = 0; i < 2; i++) {
        if (exp1[0].execution.receptionrequestmaster[i] != MPI_REQUEST_NULL) {
            MPI_Cancel(&exp1[0].execution.receptionrequestmaster[i]);
            MPI_Wait(&exp1[0].execution.receptionrequestmaster[i], MPI_STATUS_IGNORE);
        }
    }

    for (i = 0; i < 2; i++) {
            free(exp1[0].execution.receptionbuffermaster[i] );
            free(exp1[0].execution.sendbuffermaster[i] );
    }

    free(exp1[0].execution.receptionbuffermaster );
    exp1[0].execution.receptionbuffermaster = NULL;
    free(exp1[0].execution.sendbuffermaster );
    exp1[0].execution.sendbuffermaster = NULL;
    free(exp1[0].execution.receptionrequestmaster );
    exp1[0].execution.receptionrequestmaster = NULL;
    free(exp1[0].execution.sendrequestmaster );
    exp1[0].execution.sendrequestmaster = NULL;

}




void checktimemaster_(void *exp1_, double *currenttime, int *flagoutput, int *init) {
	experiment_total *exp1;
    	exp1 = (experiment_total *) exp1_;
        double tao;
        	
        if ( *init == 0 ) {
		exp1[0].execution.currentmastertime =  *currenttime;
                *init=1;
        } else {
        	tao = *currenttime - exp1[0].execution.currentmastertime;
		if ( tao >= exp1[0].execution.mastertime) {
                        exp1[0].execution.currentmastertime =  *currenttime;
			*flagoutput=1;
		} else {
			*flagoutput=0;
		}
        }

}

// Function in which the master receives the best values
void  receivesolutionsmaster_ (void *exp1_, int *dest, double *serializedata, int *sizeser, int *result)  {
    experiment_total *exp1;
    exp1 = (experiment_total *) exp1_;   
    int flag;
    MPI_Status status;
    flag = 0;

    MPI_Test( &exp1[0].execution.receptionrequestmaster[*dest-1], &flag, &status);
    
    if (flag == 1) {
        memmove(serializedata, exp1[0].execution.receptionbuffermaster[(*dest-1)], (*sizeser)*sizeof(double));
//      free(exp1[0].execution.receptionbuffermaster[(*dest-1)]);    
//      exp1[0].execution.receptionbuffermaster[(*dest-1)] = (double *) malloc( *sizeser * sizeof(double));
        MPI_Irecv(exp1[0].execution.receptionbuffermaster[*dest-1], *sizeser, MPI_DOUBLE,*dest, 150, MPI_COMM_WORLD, &exp1[0].execution.receptionrequestmaster[*dest-1]);
            
    } else flag=0;
    *result=flag;
}



// Function in which the master updates the slaves with a value
void masterupdatesolutionslaves_( void *exp1_, double *serializedata, int *sizeser, int *sender, int *init) {
    experiment_total *exp1;
    exp1 = (experiment_total *) exp1_;   
    int i, flag;
    MPI_Status status; 
    
    for (i = 0; i < (exp1[0].execution.NPROC-1); i++) {
           /* D-C: the previous broadcast to this slave may still be in
            * flight; overwriting its buffer here corrupted that message and
            * leaked the request handle. Skip this slave for this round
            * instead of waiting for it: the slave side
            * (returnwindowvalueslave_) drains every queued update in a loop
            * and keeps only the latest one, so a skipped round is invisible
            * to the protocol. An MPI_Wait here, in contrast, can stall the
            * master for the whole duration of a slave's local solve as soon
            * as the message exceeds the eager limit and the send becomes a
            * rendezvous. The destructor still waits on the slot, so nothing
            * leaks. */
           flag = 0;
           MPI_Test(&exp1[0].execution.sendrequestmaster[i], &flag, MPI_STATUS_IGNORE);
           if (!flag) {
               masterupdate_skipped_rounds++;
               continue;
           }
	       memmove(exp1[0].execution.sendbuffermaster[i], serializedata, *sizeser*sizeof(double));
	       MPI_Isend(exp1[0].execution.sendbuffermaster[i], *sizeser, MPI_DOUBLE,i+1, 150, MPI_COMM_WORLD,&exp1[0].execution.sendrequestmaster[i]);
    }
}


// Function in which the slave takes the value in its reception buffer, if there is one
void returnwindowvalueslave_(void *exp1_, double *serializedata, int *sizeser, int *returnflag) {
    experiment_total *exp1;
    exp1 = (experiment_total *) exp1_;   
    int flag;
    MPI_Status status;
 

    flag = 1;
    *returnflag = 0;
    while (flag != 0) {
        flag = 0;
	MPI_Test( exp1[0].execution.receptionrequestslave, &flag, MPI_STATUS_IGNORE);
    	if (flag == 1) {
    		memmove( serializedata,exp1[0].execution.receptionbufferslave, *sizeser*sizeof(double));
        	MPI_Irecv(exp1[0].execution.receptionbufferslave, *sizeser, MPI_DOUBLE, 0, 150, MPI_COMM_WORLD, exp1[0].execution.receptionrequestslave);
        	*returnflag = 1;
    	}  
    }
}


// Function in which the slave sends its best solution to the master
void sendbestsolutionslave_ (void *exp1_, double *serializedata, int *sizeser, int *init) {
    experiment_total *exp1;
    exp1 = (experiment_total *) exp1_;   
    MPI_Status status;
    
    if (*init == 0) {
        *init = 1;
    }
    else {
        /* THE PREVIOUS SEND, BUT NOT PAST THE END OF THE RUN. It is matched
         * only when the master tests its slot for this worker again, and a
         * master that has left its loop never will: with a message above the
         * eager limit a plain MPI_Wait here blocked this worker inside its loop
         * for good while the master waited in the barrier after its own loop
         * (seen in the 2026-11-13 validation once the destructors no longer
         * blocked: 12 COSHADE ranks on one core, B1-sized messages). So the
         * wait polls, and gives up once a stop is known on this rank: the
         * previous message stays in flight (its buffer untouched) for the
         * teardown to complete, and this one, which the master would no longer
         * read, is not sent. Until a stop is known the behaviour is the old
         * one: wait until the previous send is matched. The callers cannot
         * tell a skipped offer from a sent one, so COSHADE's reception count
         * `sent` and the logfile's "slave final send" line include it
         * (docs/output_formats.md); the teardown line on stderr counts the
         * offers skipped. */
        int done = 0;
        for (;;) {
            MPI_Test(exp1[0].execution.sendrequestslave, &done, &status);
            if (done) break;
            if (cooperation_stop_known(exp1)) {
                sends_skipped_after_stop++;
                return;
            }
        }
    }

    memmove ( exp1[0].execution.sendbufferslave , serializedata, *sizeser * sizeof(double) );    
    MPI_Isend( exp1[0].execution.sendbufferslave , *sizeser, MPI_DOUBLE, 0, 150,
                MPI_COMM_WORLD, exp1[0].execution.sendrequestslave);  

}



// Function in which the slaves and the master initialise their reception and send buffers and requests
void asynchinitmasterandwindows_(void *exp1_, int *sizeser ) {
    experiment_total *exp1;
    exp1 = (experiment_total *) exp1_;       
    int i;
    int SIZE_ADAP;

    /* 12, not 9: COSHADE answers an adaptation request with 12 doubles on the
       same tag (coshade_collective.c). A 9-double saCeSS message into a
       12-slot receive completes normally, and checkadaptsettings_ keeps
       re-posting its own 9. Only the allocation and the first Irecv change. */
    SIZE_ADAP = 12;
     exp1[0].execution.sendrequestslave = (MPI_Request *) malloc(sizeof(MPI_Request));
     exp1[0].execution.sendbufferslave = (double  *) malloc((*sizeser)*  sizeof(double) );

     exp1[0].execution.receptionrequestslave= (MPI_Request *) malloc(sizeof(MPI_Request));
     exp1[0].execution.receptionbufferslave = (double  *) malloc((*sizeser)*  sizeof(double) );
     
     exp1[0].execution.adaptation_slave_recv = (MPI_Request  *) malloc( sizeof(MPI_Request) );
     exp1[0].execution.adaptation_slave_buffer_recv = (double  *) malloc( SIZE_ADAP * sizeof(double) );
     
     exp1[0].execution.adaptation_slave_send = (MPI_Request  *) malloc( sizeof(MPI_Request) );
     exp1[0].execution.adaptation_slave_buffer_send = (int  *) malloc(  sizeof(int) );

     // D-C: every request slot must be safe to wait on, even on a rank that never posts on it.
     *(exp1[0].execution.sendrequestslave) = MPI_REQUEST_NULL;
     *(exp1[0].execution.receptionrequestslave) = MPI_REQUEST_NULL;
     *(exp1[0].execution.adaptation_slave_send) = MPI_REQUEST_NULL;
     *(exp1[0].execution.adaptation_slave_recv) = MPI_REQUEST_NULL;

     for (i=0;i<(*sizeser);i++) {
        exp1[0].execution.receptionbufferslave[i] = DBL_MAX;
     }

// MASTER
     if (exp1[0].execution.idp == 0) {
     	 exp1[0].execution.receptionbuffermaster = (double **) malloc((exp1[0].execution.NPROC-1)* sizeof (double *));
     	 exp1[0].execution.sendbuffermaster = (double **) malloc((exp1[0].execution.NPROC-1)* sizeof (double *));
         
         exp1[0].execution.adaptation_master_buffer_recv = (int *) malloc( (exp1[0].execution.NPROC-1) * sizeof(int) );
         exp1[0].execution.adaptation_master_buffer_send = (double **) malloc( (exp1[0].execution.NPROC-1) * sizeof(double *) );
                  
     	 exp1[0].execution.receptionrequestmaster = (MPI_Request *) malloc((exp1[0].execution.NPROC-1) * sizeof (MPI_Request));
         exp1[0].execution.sendrequestmaster      = (MPI_Request *) malloc((exp1[0].execution.NPROC-1) * sizeof (MPI_Request)); 

         exp1[0].execution.adaptation_master_recv = (MPI_Request *) malloc((exp1[0].execution.NPROC-1) * sizeof (MPI_Request)); 
         exp1[0].execution.adaptation_master_send = (MPI_Request *) malloc((exp1[0].execution.NPROC-1) * sizeof (MPI_Request)); 
         
         for (i = 0; i < (exp1[0].execution.NPROC-1); i++) {
	      exp1[0].execution.receptionbuffermaster[i] = (double *) malloc((*sizeser)* sizeof (double));
              exp1[0].execution.adaptation_master_buffer_send[i] = (double *) malloc( SIZE_ADAP * sizeof (double));
              
	      exp1[0].execution.sendbuffermaster[i] = (double *) malloc((*sizeser)* sizeof (double));

              exp1[0].execution.sendrequestmaster[i] = MPI_REQUEST_NULL;
              exp1[0].execution.adaptation_master_send[i] = MPI_REQUEST_NULL;

              MPI_Irecv(exp1[0].execution.receptionbuffermaster[i], *sizeser, MPI_DOUBLE,i+1, 150,
                 MPI_COMM_WORLD, &exp1[0].execution.receptionrequestmaster[i]);
              
              MPI_Irecv(&exp1[0].execution.adaptation_master_buffer_recv[i], 1, MPI_INT,i+1, 155,
                 MPI_COMM_WORLD, &exp1[0].execution.adaptation_master_recv[i]);              
         }

    } else {
// SLAVES
       MPI_Irecv(exp1[0].execution.receptionbufferslave, *sizeser, MPI_DOUBLE,0, 150,
                 MPI_COMM_WORLD, exp1[0].execution.receptionrequestslave );
       
       MPI_Irecv(exp1[0].execution.adaptation_slave_buffer_recv, SIZE_ADAP, MPI_DOUBLE,0, 155,
                 MPI_COMM_WORLD, exp1[0].execution.adaptation_slave_recv );       
       
    } 
     
}


void adaptationcheck_(void *exp1_, int *resultflag_adapt, int *idslave_to_adapt) {
    experiment_total *exp1;    
    int i, flag;

    exp1 = (experiment_total *) exp1_;  
    *resultflag_adapt = 0;   
    *idslave_to_adapt = -1;
    
    for (i=0;i<(exp1[0].execution.NPROC-1);i++) {
        MPI_Test(&(exp1[0].execution.adaptation_master_recv[i]),&flag,MPI_STATUS_IGNORE);
        
        if ((flag == 1)){
            *resultflag_adapt = exp1[0].execution.adaptation_master_buffer_recv[i];
            *idslave_to_adapt = i;
            
            MPI_Irecv(&exp1[0].execution.adaptation_master_buffer_recv[i], 1, MPI_INT,i+1, 155,
                 MPI_COMM_WORLD, &exp1[0].execution.adaptation_master_recv[i]);              
            break;
        }
    }
    
    
}

void adaptationsendmaster_(void *exp1_, int *idsend, int *size_dim, int *ncounter, double *balance, int *accept,
			int *gsolver, int *size_de, double *f, double *cr, int *mt_str) {
    experiment_total *exp1;    
    double *buffersend;
    exp1 = (experiment_total *) exp1_;  
    int SIZE_ADAP;

    SIZE_ADAP = 9;   

    /* D-C: the previous adaptation message to this slave may still be in
     * flight and it is sent from this very buffer, so it has to complete
     * before we refill it. */
    if (exp1[0].execution.adaptation_master_send[*idsend-1] != MPI_REQUEST_NULL)
        MPI_Wait(&exp1[0].execution.adaptation_master_send[*idsend-1], MPI_STATUS_IGNORE);

    buffersend = exp1[0].execution.adaptation_master_buffer_send[*idsend-1];

    buffersend[0] = (double) *size_dim;
    buffersend[1] = (double) *ncounter;
    buffersend[2] = *balance;
    buffersend[3] = *accept;
    buffersend[4] = (double) *gsolver;
    buffersend[5] = (double) *size_de;
    buffersend[6] = *f;
    buffersend[7] = *cr;
    buffersend[8] = (double) *mt_str;
    
    MPI_Isend(buffersend, SIZE_ADAP, MPI_DOUBLE, *idsend, 155, 
            MPI_COMM_WORLD, &exp1[0].execution.adaptation_master_send[*idsend-1] );

}


void sendslaveadaptsignal_(void *exp1_, int *code) {
    experiment_total *exp1;
    exp1 = (experiment_total *) exp1_;

    /* D-C. This used to MPI_Isend a stack local and return: the buffer died
     * with the frame while the transfer was still pending, and the request
     * was never completed. Send from the heap slot allocated in
     * asynchinitmasterandwindows_ instead, and let the previous signal
     * finish before refilling it. */
    if (*(exp1[0].execution.adaptation_slave_send) != MPI_REQUEST_NULL)
        MPI_Wait(exp1[0].execution.adaptation_slave_send, MPI_STATUS_IGNORE);

    exp1[0].execution.adaptation_slave_buffer_send[0] = *code;
    MPI_Isend(exp1[0].execution.adaptation_slave_buffer_send, 1, MPI_INT, 0, 155,
            MPI_COMM_WORLD, exp1[0].execution.adaptation_slave_send );
}


void checkadaptsettings_(void *exp1_, int *size_dim, int *ncounter, double *balance, int *adaptflag, int *accept,
	int *gsolver, int *dim_de, double *f, double *cr, int *mt_str ){ 
    experiment_total *exp1;    
    int flag;
    exp1 = (experiment_total *) exp1_;  
    int SIZE_ADAP;

    SIZE_ADAP = 9;
    
    *adaptflag = 0;
    MPI_Test(exp1[0].execution.adaptation_slave_recv, &flag, MPI_STATUS_IGNORE);
    
    if (flag == 1) {
        *size_dim = (int)       exp1[0].execution.adaptation_slave_buffer_recv[0];  
        *ncounter = (int)       exp1[0].execution.adaptation_slave_buffer_recv[1];  
        *balance  = (double)    exp1[0].execution.adaptation_slave_buffer_recv[2]; 
        *accept   = (int)       exp1[0].execution.adaptation_slave_buffer_recv[3]; 
	*gsolver  = (int)       exp1[0].execution.adaptation_slave_buffer_recv[4]; 
        *dim_de   = (int)       exp1[0].execution.adaptation_slave_buffer_recv[5];
        *f        = (double)    exp1[0].execution.adaptation_slave_buffer_recv[6];
	*cr       = (double)    exp1[0].execution.adaptation_slave_buffer_recv[7];
	*mt_str   = (int)       exp1[0].execution.adaptation_slave_buffer_recv[8];
        *adaptflag = 1;
        
                
        MPI_Irecv(exp1[0].execution.adaptation_slave_buffer_recv, SIZE_ADAP, MPI_DOUBLE,0, 155,
                 MPI_COMM_WORLD, exp1[0].execution.adaptation_slave_recv );  
    }
    
}


void destroyasynchinitmasterandwindows_(void *exp1_) {
    experiment_total *exp1;
    exp1 = (experiment_total *) exp1_;        
    int i;
    MPI_Status st_cancel;

    /* D-C: complete the sends before touching the receives; cancelling first
     * would leave a peer's pending send with nothing to match. The barrier then
     * keeps a rank from cancelling while another one is still completing.
     *
     * Neither step may block (TEARDOWN WITHOUT A BLOCKING WAIT, top of the
     * file). A posted receive does not guarantee a match: the master holds ONE
     * tag-150 slot per worker and each worker one from the master, and a slot
     * that filled after its owner's last test stops the next message dead. That
     * message is a rendezvous above the eager limit, so the sender's MPI_Wait
     * never returned while its receiver sat in MPI_Barrier. Hence the polling
     * wait and the non-blocking barrier, both draining tags 150 and 155. */
    {
        static const int coop_tags[2] = {150, 155};
        int pending = 0;

        if (exp1[0].execution.idp == 0) {
            for (i = 0; i < (exp1[0].execution.NPROC-1); i++) {
                pending += teardown_wait_draining(&exp1[0].execution.sendrequestmaster[i], coop_tags, 2);
                pending += teardown_wait_draining(&exp1[0].execution.adaptation_master_send[i], coop_tags, 2);
            }
        } else {
            pending += teardown_wait_draining(exp1[0].execution.sendrequestslave, coop_tags, 2);
            pending += teardown_wait_draining(exp1[0].execution.adaptation_slave_send, coop_tags, 2);
        }

        /* collective: every rank must reach this */
        teardown_barrier_draining(coop_tags, 2);
        teardown_finish(exp1[0].execution.idp, pending);
    }

    /* Cancel the still-pending non-blocking receives BEFORE freeing their
     * buffers. Otherwise UCX may deliver a message into a freed buffer on the
     * next solve -> heap-use-after-free (104-byte write) that corrupts the heap
     * and later crashes unrelated code (plot/malloc). One MPI_Cancel+MPI_Wait
     * per Irecv posted in asynchinitmasterandwindows_ / reposted during the run. */
    if (exp1[0].execution.idp == 0) {
        for (i = 0; i < (exp1[0].execution.NPROC-1); i++) {
            MPI_Cancel(&exp1[0].execution.receptionrequestmaster[i]);
            MPI_Wait(&exp1[0].execution.receptionrequestmaster[i], &st_cancel);
            MPI_Cancel(&exp1[0].execution.adaptation_master_recv[i]);
            MPI_Wait(&exp1[0].execution.adaptation_master_recv[i], &st_cancel);
        }
    } else {
        MPI_Cancel(exp1[0].execution.receptionrequestslave);
        MPI_Wait(exp1[0].execution.receptionrequestslave, &st_cancel);
        MPI_Cancel(exp1[0].execution.adaptation_slave_recv);
        MPI_Wait(exp1[0].execution.adaptation_slave_recv, &st_cancel);
    }

    // MASTER
    free(exp1[0].execution.sendbufferslave);
    exp1[0].execution.sendbufferslave=NULL;
    free(exp1[0].execution.receptionbufferslave);
    exp1[0].execution.receptionbufferslave=NULL;   
    
    if (exp1[0].execution.idp == 0) {
        for (i = 0; i < (exp1[0].execution.NPROC-1); i++) {
            free(exp1[0].execution.receptionbuffermaster[i] );
            free(exp1[0].execution.sendbuffermaster[i] );
            free(exp1[0].execution.adaptation_master_buffer_send[i] );
        }
        /* The outer double** arrays and the adaptation buffers were leaked:
         * only the rows were freed above. */
        free(exp1[0].execution.receptionbuffermaster );
        exp1[0].execution.receptionbuffermaster = NULL;
        free(exp1[0].execution.sendbuffermaster );
        exp1[0].execution.sendbuffermaster = NULL;
        free(exp1[0].execution.adaptation_master_buffer_send );
        exp1[0].execution.adaptation_master_buffer_send = NULL;
        free(exp1[0].execution.adaptation_master_buffer_recv );
        exp1[0].execution.adaptation_master_buffer_recv = NULL;

        free(exp1[0].execution.receptionrequestmaster );
        exp1[0].execution.receptionrequestmaster = NULL;
        free(exp1[0].execution.sendrequestmaster );
        exp1[0].execution.sendrequestmaster = NULL;
        free(exp1[0].execution.adaptation_master_send );
        exp1[0].execution.adaptation_master_send = NULL;
        free(exp1[0].execution.adaptation_master_recv );
        exp1[0].execution.adaptation_master_recv = NULL;

        /* One line per solve: how often the master had to skip a slave whose
         * previous update was still in flight (see masterupdatesolutionslaves_).
         * Only printed when it actually happened, so a suite / n_run>1 run does
         * not get one line of noise per constructor/destructor cycle. */
        if (masterupdate_skipped_rounds > 0) {
            fprintf(stderr,
                    "[hpcopt] masterupdatesolutionslaves: %ld diffusion round(s) skipped, "
                    "the previous update to that slave was still in flight\n",
                    masterupdate_skipped_rounds);
        }
        masterupdate_skipped_rounds = 0;
    }
    free( exp1[0].execution.adaptation_slave_buffer_send );
    exp1[0].execution.adaptation_slave_buffer_send = NULL;
    free( exp1[0].execution.adaptation_slave_buffer_recv );
    exp1[0].execution.adaptation_slave_buffer_recv = NULL;
    free( exp1[0].execution.adaptation_slave_send );
    exp1[0].execution.adaptation_slave_send = NULL;
    free( exp1[0].execution.adaptation_slave_recv );
    exp1[0].execution.adaptation_slave_recv = NULL;
    free( exp1[0].execution.receptionrequestslave );
    exp1[0].execution.receptionrequestslave = NULL;
    free( exp1[0].execution.sendrequestslave );
    exp1[0].execution.sendrequestslave = NULL;

}

void chargecooperativeparametersfortran_(void *exp1_, int *NP, int *tam, int *idp, double *ftarget, long *maxfunevals ) {
    experiment_total *exp1;
    exp1 = (experiment_total *) exp1_;
    
    exp1[0].execution.num_it = exp1[0].par_st->migration_freq_ite;
    exp1[0].execution.max_time_ite = exp1[0].par_st->max_time_ite;
    exp1[0].execution.NPROC = exp1[0].par_st->NPROC;
    exp1[0].execution.st_sent = 0;
    exp1[0].execution.stuckcond_lowVar = (int) 30 * exp1[0].execution.NPROC ;
    exp1[0].execution.minvarcondition = 1e-10 / exp1[0].execution.NPROC ;
    exp1[0].execution.stuckcount = 0;
    exp1[0].execution.migra_asin_wait = 0;
    exp1[0].execution.contadorMigra = 0;
    exp1[0].execution.enterMigrat = 0;  
    exp1[0].execution.migration = 0;
    exp1[0].execution.ftarget = *ftarget;
    exp1[0].execution.maxfunevals = *maxfunevals;
    exp1[0].execution.max_time_ite_last = 0.0;
    exp1[0].execution.max_eval_ite_last = 0.;
    *idp = exp1[0].execution.idp;
    exp1[0].execution.tam = *NP;
    *tam = exp1[0].execution.tam;
    exp1[0].execution.NM = exp1[0].par_st->migration_size;
    exp1[0].execution.NP = *NP;

    /* saCeSS AND COSHADE: <maxevaluation> IS THE RUN'S TOTAL (ls_budget.c,
       budget_count_*), configured for this solve before any of its
       evaluations. Every MPI method calls this function first thing, on every
       rank; for every version but 3 and 8 the call only records that the
       exchange is off, and nothing they do changes. The experiment goes with
       it: the evaluation bound reads its <maxtime> and initTIME (written after
       this call, by saveinittime) when it needs them. */
    budget_count_configure(getnumversion(exp1), exp1[0].execution.NPROC,
                           exp1[0].execution.idp, evaluating_processes(exp1),
                           exp1[0].execution.maxfunevals, (void *) exp1);
}

void createcooperativetopologyess_(void *exp){
    
    experiment_total *exp1;
    
    exp1 = (experiment_total *) exp;
    createtopology_(exp1);
    MPI_Comm_rank(exp1[0].execution.topology.comunicator, &(exp1[0].execution.idp));
    
    
}



void initcooperativestoppingcriteriaessmaster_( void *exp) {
    int i;
    experiment_total *exp1;
    exp1 = (experiment_total *) exp;

    exp1[0].execution.st = (int *) malloc((exp1[0].execution.NPROC-1) * sizeof (int));
    exp1[0].execution.request_recept = (MPI_Request *) malloc((exp1[0].execution.NPROC-1) * sizeof (MPI_Request));

    for (i = 0; i < exp1[0].execution.NPROC-1; i++) {
        exp1[0].execution.st[i] = 0;
        MPI_Irecv(&(exp1[0].execution.st[i]), 1, MPI_INT,i+1, 200, MPI_COMM_WORLD, &(exp1[0].execution.request_recept[i]));
    }
}


void initcooperativestoppingcriteriaessslave_( void *exp) {
    int i;
    experiment_total *exp1;
    exp1 = (experiment_total *) exp;

    exp1[0].execution.st = (int *) malloc(sizeof (int));
    exp1[0].execution.request_recept = (MPI_Request *) malloc( sizeof (MPI_Request));

    exp1[0].execution.st[0] = 0;
    MPI_Irecv(exp1[0].execution.st, 1, MPI_INT, 0, 200, MPI_COMM_WORLD, &exp1[0].execution.request_recept[0] );
}


static int peer_stop_arrived(experiment_total *exp1);

/* The stop probe of the evaluation bound (ls_budget.c, "A WORKER THE RUN HAS
   LEFT BEHIND"): peer_stop_arrived, through the void * the callback takes. */
static int budget_stop_probe(void *exp)
{
    return peer_stop_arrived((experiment_total *) exp);
}

void initcooperativestoppingcriteriaess_( void *exp) {
    int i;
    experiment_total *exp1;
    exp1 = (experiment_total *) exp;

    exp1[0].execution.st = (int *) malloc(exp1[0].execution.NPROC * sizeof (int));
    exp1[0].execution.request_recept = (MPI_Request *) malloc(exp1[0].execution.NPROC * sizeof (MPI_Request));

    for (i = 0; i < exp1[0].execution.NPROC; i++) {
        exp1[0].execution.st[i] = 0;
        MPI_Irecv(&(exp1[0].execution.st[i]), 1, MPI_INT,
                i, 200, MPI_COMM_WORLD, &(exp1[0].execution.request_recept[i]));
    }
    /* saCeSS and COSHADE: the gate of the evaluation bound reads these
       receives from here on, so that a worker whose view lags a run that has
       already stopped refuses instead of finishing its iteration. Only while
       they exist: finalizecooperativestoppingcriteriaess_ clears the probe
       before it frees them. Every other version arms no gate, so it is never
       asked. */
    if (budget_count_total()) budget_count_stop_probe(budget_stop_probe, exp1);
}

double * initsendbufferess_(void *exp, int *D) {
    experiment_total *exp1;    
    exp1 = (experiment_total *) exp;
    double *sendB;
    
    
    exp1[0].execution.size_send_buffer = 100;
    exp1[0].execution.send_id = 0;
    sendB = (double *) malloc(exp1[0].execution.size_send_buffer * exp1[0].execution.NM * (*D+1) * sizeof(double) );
    
    return sendB;
}

double * returnssendbufferess_(void *exp,  int *D, double *sendB) {
    experiment_total *exp1;    
    int id;
    exp1 = (experiment_total *) exp;

    id = exp1[0].execution.send_id;
    exp1[0].execution.send_id = exp1[0].execution.send_id + 1;
    if (exp1[0].execution.send_id > exp1[0].execution.size_send_buffer) {
        
        exp1[0].execution.send_id = 0;
    }
    
    return &sendB[id*exp1[0].execution.NM*(*D+1)];
}

void destroysendbufferess_(void *vect) {
    if (vect != NULL) {
        free(vect);
        vect = NULL;
    }
}

int checkcooperativemigrationcriteriaess_(void *exp) {
    experiment_total *exp1;
    exp1 = (experiment_total *) exp;
    
        if ( exp1[0].execution.NPROC != 1 ) {
            
            if (exp1[0].execution.num_it != -1) {
                exp1[0].execution.contadorMigra= exp1[0].execution.contadorMigra+1;
                if ( exp1[0].execution.contadorMigra >=  exp1[0].execution.num_it) {
                    exp1[0].execution.enterMigrat = 1;
                    exp1[0].execution.contadorMigra = 0;
                    return 1;
                } else return 0;
            } else return 0;
                    
        } else return 0;
    
}

int checkcooperativemigrationcriteriacessinner_(void *exp) {
    experiment_total *exp1;
    double time, currenttime, inittime;
    int return_mig;
    
    exp1 = (experiment_total *) exp;
    exp1[0].execution.enterMigrat = 0;
    return_mig = 0;
        if ( exp1[0].execution.NPROC != 1 ) {
            if (exp1[0].execution.max_time_ite != -1.0 ) {
                    inittime= returninittime_(exp1);
                    currenttime = calctimempi_(exp1, &inittime);
                    time = currenttime - exp1[0].execution.max_time_ite_last;
                    if ( time >=  exp1[0].execution.max_time_ite) {
                        return_mig = 1;
                    } else {
                        return_mig = 0;
                    }      
            }  else return_mig = 0;   
        } else return_mig = 0;
    
    return return_mig;
}

int checkcooperativemigrationcriteriacess_(void *exp, double *currenttime) {
    experiment_total *exp1;
    double time;
    
    exp1 = (experiment_total *) exp;
    exp1[0].execution.enterMigrat = 0;
        if ( exp1[0].execution.NPROC != 1 ) {

            if (exp1[0].execution.max_time_ite > 0.0 ) {
                if (exp1[0].execution.idp > 0) {
                    time = *currenttime - exp1[0].execution.max_time_ite_last;
                    if ( time >=  exp1[0].execution.max_time_ite) {
                        exp1[0].execution.enterMigrat = 1;
                    }

                } else {
                    exp1[0].execution.enterMigrat = 1;
                }               
            }     
        }
    
    return exp1[0].execution.enterMigrat;
}

void incrementmaxtimemig_(void *exp) {
    experiment_total *exp1;
    double inittime, currenttime;
    
    exp1 = (experiment_total *) exp;
    
    inittime= returninittime_(exp1);
       
    exp1[0].execution.max_time_ite_last = MPI_Wtime() - inittime;
    
}





/* A PEER HAS ALREADY TOLD THIS RANK THE SOLVE IS OVER: one of the tag-200
 * receives initcooperativestoppingcriteriaess_ posted (one per rank, its own
 * included and never matched) has completed. MPI_Request_get_status does not
 * free the request, so the poll of the method still finds it and sets fin = 3;
 * a request that poll has already completed is MPI_REQUEST_NULL, which it
 * reports as complete too. The array has NPROC entries: the six methods that
 * reach asynchronousstoppingcriteriaess_ post it with
 * initcooperativestoppingcriteriaess_ (the master and slave variants above post
 * fewer and have no caller). Asked for saCeSS and COSHADE only: by their stop
 * test below, and by the gate of the evaluation bound through
 * budget_stop_probe. */
static int peer_stop_arrived(experiment_total *exp1)
{
    int i, flag;

    if (exp1[0].execution.request_recept == NULL) return 0;
    for (i = 0; i < exp1[0].execution.NPROC; i++) {
        if (i == exp1[0].execution.idp) continue;
        flag = 0;
        MPI_Request_get_status(exp1[0].execution.request_recept[i], &flag, MPI_STATUS_IGNORE);
        if (flag) return 1;
    }
    return 0;
}

void asynchronousstoppingcriteriaess_(void *exp, int *stop, long *evaluation_local, double *best, double *cputime, double *maxtime, int *stopOptimization) {
    experiment_total *exp1;
    int i;
    MPI_Request mpir;
    /* saCeSS and COSHADE (budget_count_total): the run's total as this rank
       knows it, and whether this call tripped the evaluation stop. */
    int  total_run, evals_reached, tripped = 0;
    long total = 0;
    exp1 = (experiment_total *) exp;
    
    /* saCeSS AND COSHADE: <maxevaluation> IS THE RUN'S TOTAL, over every
       rank. The run's total as this rank knows it is its own count plus the
       last count every other rank sent (ls_budget.c, budget_count_sync, which
       also sends this rank's count when the budget left says it is time to).
       Synced on every call, whatever the stop already is, so that a rank keeps
       reporting while it stops. Every other method makes no such call. */
    total_run = budget_count_total();
    if (total_run) total = budget_count_sync(*evaluation_local, 0);

    if (*stop < 1) {

        if (total_run) {
            /* The view is a lower bound of the true total, so this stop can
               only be late, never early. Not on a rank that does not decide it
               -- rank 0, which runs the master loop and does not evaluate in
               it (it still tests time and target) -- and not on a rank a peer
               has already stopped: its poll sets fin = 3 next, while a rank
               that tripped the evaluation stop itself would run the final
               refinement too. Nor on a follower of the evaluation bound
               (ls_budget.c, "WHO TRIPS"): a worker that learned from a flagged
               count that another worker's view reached the budget, one whose
               gate found a peer's stop signal (budget_stop_probe), or a
               crosser that heard a lower-ranked one. It waits for that rank's
               stop signal instead of tripping, and refining, too. The rule is
               budget_count_trips (ls_budget.c), the one block 1bt's harness
               applies; the peer's stop is tested here. */
            evals_reached = budget_count_trips(total, exp1[0].execution.maxfunevals) &&
                            !peer_stop_arrived(exp1);
        } else {
        /* THE RANKS THAT EVALUATE, not the ranks that exist. On saCeSS,
           hyper, saCDE and coshade rank 0 runs asynchronous_master_acess
           and never calls the objective, so multiplying this rank's count
           by NPROC claimed a half (at 2 ranks) or a third (at 3) more
           evaluations than the run had made, and <maxevaluation> was
           under-spent by that factor. evaluating_processes
           (structure_paralleltestbed.c) is the ONE definition, shared by
           the four stop sites in this file and by the global budget
           guard in ls_budget.c; for the methods that evaluate on every
           rank -- CeSS, aCeSS_dist, eSSm -- it returns NPROC and nothing
           about them changes. */
            evals_reached = (*evaluation_local * evaluating_processes(exp1) >= exp1[0].execution.maxfunevals);
        }
        if (evals_reached) {
            *stop = 1; 
            tripped = total_run;
        }
        else if (*cputime >= *maxtime) {
            *stop = 2; 
        } else if (*stopOptimization == 1) {
            *stop = 4; 
        } else if (*best < exp1[0].execution.ftarget) {
            *stop = 3;
        }
    } 
    /* ONCE. This ran on every call for the rest of the solve, and each peer has
       exactly one Irecv posted per source, so every message after the first
       stayed in the MPI queue -- where the NEXT solve's Irecvs found it and
       stopped that solve on the spot. st_sent doubles as the latch;
       chargecooperativeparametersfortran_ clears it at the start of each solve.
       mpir was also overwritten on each turn of the loop and never waited on,
       so the requests leaked; freeing them is safe because the send buffer is a
       field of the experiment, which outlives the transfer. */
    if (*stop > 0 && exp1[0].execution.st_sent == 0) {
        exp1[0].execution.st_sent = 1;
        for (i = 0; i < exp1[0].execution.NPROC; i++) {
            if (exp1[0].execution.idp != i) {
                MPI_Isend(&(exp1[0].execution.st_sent), 1, MPI_INT, i, 200, MPI_COMM_WORLD, &mpir);
                MPI_Request_free(&mpir);
            }
        }
    }
    /* saCeSS and COSHADE: a rank that tripped the evaluation stop sends its
       final count at once, AFTER its stop signal, so that a peer that receives
       the count -- and sees the budget reached -- has normally matched the stop
       first and takes fin = 3 instead of refining too. (Open MPI matches the
       messages of one sender in the order they were sent, whatever the tag;
       the standard promises it only per receive, so this narrows the window
       rather than closing it.) Only on an evaluation trip, so a run bounded by
       time sends no count at all.
       What keeps a second worker from tripping is mostly earlier than this.
       A worker whose view reaches the budget at a refresh of the evaluation
       bound, inside an iteration, sends its count flagged at once, so a peer
       that receives it before its own stop test becomes a follower and does not
       trip (budget_count_trips, above). A worker that crosses here, at the
       stop test itself, syncs and trips in the same call: its flag has no lead
       time, and a peer crossing in the same instant may trip too. Both trippers
       then refine; that is tolerated and measured. */
    if (tripped) (void) budget_count_sync(*evaluation_local, 1);

}


/* The counterpart initcooperativestoppingcriteriaess_ never had.
 *
 * Leaving the Irecvs posted is what carried the stop signal from one solve into
 * the next; leaving the tag undrained is what carried the surplus messages. So
 * both are dealt with here, between two barriers: the first says nobody is
 * still sending, the second that nobody moves on until every rank is clean.
 *
 * gatherresultsess_ has had the cancel half of this since the beginning and has
 * never been called by anything. */
void finalizecooperativestoppingcriteriaess_(void *exp)
{
    experiment_total *exp1 = (experiment_total *) exp;
    int i, flag, drop;
    MPI_Status status;

    MPI_Barrier(MPI_COMM_WORLD);

    /* The receives the evaluation bound's stop probe reads go below. */
    budget_count_stop_probe(NULL, NULL);
    if (exp1[0].execution.request_recept != NULL) {
        for (i = 0; i < exp1[0].execution.NPROC; i++) {
            flag = 0;
            MPI_Test(&(exp1[0].execution.request_recept[i]), &flag, MPI_STATUS_IGNORE);
            if (!flag) {
                MPI_Cancel(&(exp1[0].execution.request_recept[i]));
                MPI_Wait(&(exp1[0].execution.request_recept[i]), MPI_STATUS_IGNORE);
            }
        }
        free(exp1[0].execution.request_recept);
        exp1[0].execution.request_recept = NULL;
    }
    if (exp1[0].execution.st != NULL) {
        free(exp1[0].execution.st);
        exp1[0].execution.st = NULL;
    }

    /* Whatever arrived after its Irecv had already been consumed. */
    do {
        flag = 0;
        MPI_Iprobe(MPI_ANY_SOURCE, 200, MPI_COMM_WORLD, &flag, &status);
        if (flag)
            MPI_Recv(&drop, 1, MPI_INT, status.MPI_SOURCE, 200,
                     MPI_COMM_WORLD, MPI_STATUS_IGNORE);
    } while (flag);

    MPI_Barrier(MPI_COMM_WORLD);
}


void synchronousstoppingcriteriawithrestartess_(void *exp, int *stop, long *evaluation_local, double *best, double *matrix, int *D) {
    experiment_total *exp1;
    int i;
    exp1 = (experiment_total *) exp;


    if (*stop < 1) {
        /* evaluating_processes, not NPROC: see asynchronousstoppingcriteriaess_
           above. One meaning for <maxevaluation> at all four stop sites. */
        if (*evaluation_local * evaluating_processes(exp1) >= exp1[0].execution.maxfunevals) {
            *stop = 2;
        } else if ((*best < exp1[0].execution.ftarget)
                || (exp1[0].execution.stuckcount > exp1[0].execution.stuckcond_lowVar &&
                (sumvar(matrix, exp1[0].execution.tam, *D) / *D) < exp1[0].execution.minvarcondition)
                ) {
            if (*stop < 1) {
                *stop = 1;
                for (i = 0; i < exp1[0].execution.NPROC; i++) {
                    if (exp1[0].execution.idp != i) {
                        exp1[0].execution.st_sent = 1;
                        MPI_Send(&(exp1[0].execution.st_sent), 1, MPI_INT, i, 200, MPI_COMM_WORLD);
                    }
                }
            }

        }
    }

}

void synchronousstoppingcriteriacess_(void *exp, int *stop, long *evaluation_local, double *best, double *cputime, double *maxtime, int *stopOptimization) {
    experiment_total *exp1;
    int i;
    exp1 = (experiment_total *) exp;
    

    if (*stop < 1) {
        /* evaluating_processes, not NPROC: see asynchronousstoppingcriteriaess_
           above. One meaning for <maxevaluation> at all four stop sites. */
        if (*evaluation_local * evaluating_processes(exp1) >= exp1[0].execution.maxfunevals) {
            *stop = 1; 
        }
        else if (*cputime >= *maxtime) {
            *stop = 2; 
        } else if (*stopOptimization == 1) {
            *stop = 4; 
        } else if (*best < exp1[0].execution.ftarget) {
            *stop = 3;
        }
     
        if ((*stop == 4) || (*stop == 3)) {
                for (i = 0; i < exp1[0].execution.NPROC; i++) {
                        exp1[0].execution.st_sent = 1;
                        MPI_Send(&(exp1[0].execution.st_sent), 1, MPI_INT, i, 200, MPI_COMM_WORLD);
                }
        }
        
    }
}

void synchronousstoppingcriteriacessmaster_(void *exp, int *stop, long *evaluation_local, double *best, double *cputime, double *maxtime, int *stopOptimization) {
    experiment_total *exp1;
    int i;
    exp1 = (experiment_total *) exp;
    

    if (*stop < 1) {
        /* evaluating_processes, not NPROC: see asynchronousstoppingcriteriaess_
           above. One meaning for <maxevaluation> at all four stop sites. */
        if (*evaluation_local * evaluating_processes(exp1) >= exp1[0].execution.maxfunevals) {
            *stop = 1; 
        }
        else if (*cputime >= *maxtime) {
            *stop = 2; 
        } else if (*stopOptimization == 1) {
            *stop = 4; 
        } else if (*best < exp1[0].execution.ftarget) {
            *stop = 3;
        }
        
        if (exp1[0].execution.idp != 0) {
            if (*stop > 0) {
                exp1[0].execution.st_sent = 1;
                MPI_Send(&(exp1[0].execution.st_sent), 1, MPI_INT, 0, 200, MPI_COMM_WORLD);
            }
        }
        
    }
}

void setcountstopsvaressmaster_(void *exp, int *fin, int *exitcounter) {
    experiment_total *exp1;
    int i, counter, flag;
    exp1 = (experiment_total *) exp;
    
    
    if (exp1[0].execution.NPROC != 1) {
        MPI_Reduce(fin,exitcounter,1,MPI_INT,MPI_MAX,0,MPI_COMM_WORLD);
        MPI_Bcast(exitcounter, 1, MPI_INT, 0, MPI_COMM_WORLD);
    } else {
        if (*fin > 0)
            *exitcounter = 1;
    }
}

int cooperativempitestess_(void *exp, int *l) {
    int flag;
    experiment_total *exp1;
    
    exp1 = (experiment_total *) exp;
    flag = 0;
      
    MPI_Test(&(exp1[0].execution.request_recept[*l]), &flag, MPI_STATUS_IGNORE);
    return flag;
}


void setexpexecutionstuckcountess(void *exp, int *valor) {
    experiment_total *exp1;
    
    exp1 = (experiment_total *) exp;
    
    exp1[0].execution.stuckcount = *valor;
}


int getexpexecutionstuckcountess(void *exp) {
    experiment_total *exp1;
    
    exp1 = (experiment_total *) exp;
    
    return exp1[0].execution.stuckcount;
}


void migrationsynchcooperativesentcess_(void *exp,int *sizeD, double *matrix, double *concatmatrix, int *dim_size, int *value) {
    experiment_total *exp1;
    int t,j,contador,ssi;
    double *matrix_local;
    MPI_Status status2;

    exp1 = (experiment_total *) exp;

    if (exp1[0].execution.NPROC != 1) {
        ssi = *sizeD;
        if (exp1[0].execution.idp != 0) {
            MPI_Send(matrix, ssi*dim_size[exp1[0].execution.idp], MPI_DOUBLE, 0, 250, exp1[0].execution.topology.comunicator);
        }

        if (exp1[0].execution.idp == 0) {
            contador = 0;
            for (t = 1; t < exp1[0].execution.NPROC; t++) {
                matrix_local = (double *) malloc( ssi*dim_size[t] * sizeof(double));

                MPI_Recv(matrix_local, ssi*dim_size[t], MPI_DOUBLE, t, 250 , exp1[0].execution.topology.comunicator, &status2);
                for (j=0;j<dim_size[t];j++) {
                        memmove (&concatmatrix[ssi*j+contador], &matrix_local[j*ssi], ssi* sizeof(double));
                }


                contador=contador + ssi*(dim_size[t]);
                free(matrix_local);
                matrix_local = NULL;

            }
        }

        MPI_Bcast(concatmatrix, *value*ssi, MPI_DOUBLE, 0, MPI_COMM_WORLD);

    }
}


#endif
