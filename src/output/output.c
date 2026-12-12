/**
 * @file output.c
 * @author David R. Penas
 * @brief File containing all functions about the different outputs of the 
 * program: print screens, files logs, matlab files generation etc.
 */

#include <stdio.h>
#include <errno.h>
#include <sys/stat.h>
#include <stdlib.h>
/* sleep(), used twice below and until now with no declaration in scope. */
#include <unistd.h>
#include <time.h>
#include <string.h>
#include <math.h>
#include <structure_paralleltestbed.h>
#include <configuration.h>
#include <read_a_file_line_by_line.h>
#include <common_solver_operations.h>
#include <hdf5.h>
#include <output_hdf5.h>
#include <benchmark_functions_SystemBiology.h>
#include <float.h>
#include "sampling_space.h"   /* hpcopt_sampling_output_point: header-only, nothing to link */
/* error48, the ERROR[nn] strings. */
#include <def_errors.h>
/* ls_budget_search_ran, for the `ran` column of the LS_AUDIT rows. */
#include <ls_budget.h>
#include <method_module/eSS/coshade_collective.h>
/* This unit's own header, and the one that declares the cooperative*
   gathers it calls. Neither had ever been included here, so every entry
   point below was compiled with no prototype in scope -- which is how
   print_end_file_ came to be called with eight arguments and defined
   with four. */
#include <output.h>
#include <parallel_functions.h>
#ifdef MPI2
        #include <mpi.h>

#endif

/* Safe logfile open.  With <output>0</output> the library never calls
   initprintfile_, so test.log_output stays NULL; fopen(NULL) is undefined
   behaviour and used to segfault (e.g. printcheckvtr_ on reaching the VTR).
   Opening through one place avoids repeating the guard in ~30 log routines. */
static FILE *hpcopt_open_path(const char *path)
{
    if (path == NULL) return NULL;
    if (path[0] == '\0') return NULL;
    return fopen((char *) path, "a");
}

/* THE CONVERGENCE CSV, OPENED ONCE. printiteration_ and printiterationcess_ run
   at every iteration of every method, and they used to open <rundir>/
   convergence_id<N>.csv in append mode, seek to its end and close it each time,
   whether or not a row was due (rows are written only on an improvement): on
   Lustre an open and a close are metadata operations, ~0.25 ms against 0.06-0.2
   ms of CPU per NIST iteration, and a NIST run with its run directory there did
   1.6-11 times fewer evaluations than with it on node-local scratch (finding D
   of the NIST verification, 2026-10-23: strace, 39 568 openat and 38 786 close
   in a 30-s run; misra1a eSS + nl2sol, 2.4 M evaluations against 21.0 M).

   The file is now opened on the first write to its path and kept open, by
   this one pointer of the process, until a write to another path (the next run
   of a suite) or the end of the process; initprintfile_'s header goes through
   it too, so a run opens its file once; plot() closes it at the end of the run
   (convergence_csv_close, below). EVERY ROW IS FLUSHED AS IT IS WRITTEN:
   the file on disk is at every moment what it was before -- complete up to the
   last row, after a kill or an exit() too (the stdio buffer holds nothing
   between two calls) -- and the bytes are the same, row for row. That costs a
   write() per row, a few microseconds on the client's cache and no metadata
   operation, and rows are a small fraction of the iterations. It is also why
   the file is complete when h5out_end and jsonout_end embed it, on the rank that
   writes it, before the close. A path
   whose open failed is not retried -- the master of saCeSS keeps the run
   directory itself in output_graph, and an open of a directory in append mode
   fails (EISDIR) at every iteration -- so its iterations make no system call
   either. One process writes one such file at a time (rank N its
   convergence_id<N>.csv), and no method calls these routines from inside an
   OpenMP parallel region. */
static FILE *s_conv_fp = NULL;          /* open on s_conv_path, or NULL           */
static char  s_conv_path[1024] = "";    /* the path of the last open, or ""       */
static int   s_conv_failed = 0;         /* that open failed: not retried          */

static FILE *convergence_csv(const char *path)
{
    if (path == NULL || path[0] == '\0') return NULL;
    if (s_conv_path[0] != '\0' && strcmp(path, s_conv_path) == 0)
        return s_conv_failed ? NULL : s_conv_fp;
    if (s_conv_fp != NULL) fclose(s_conv_fp);
    s_conv_fp = fopen(path, "a");
    s_conv_failed = (s_conv_fp == NULL);
    snprintf(s_conv_path, sizeof s_conv_path, "%s", path);
    return s_conv_fp;
}

/* AND CLOSED AT THE END OF THE RUN, by plot() on every rank before anything of
   it runs (review of 2026-11-13). The per-row fflush puts every row in the
   writer's kernel, which is all a reader on the same node needs; but plot()'s
   root rank -- rank 0 in plot_file, rank 1 in plot_file_cess -- reads every
   rank's convergence_id<N>.csv to write the .m files, and when the output
   directory is on NFS (e.g. a home or storage file system mounted NFSv3 async)
   a reader on another node sees a writer's last rows only once the writer has
   closed (or fsync'd) the file: close-to-open consistency. The control closed
   after every row; with the file kept open, a multi-node run with hdf5_output
   and json_output both 0 (where nothing else fstat's the file first) could draw
   a curve without its last rows. plot() is called on every rank, in the
   single-run and the suite branch of main_file.c, after h5out_end/jsonout_end
   and before plot_file's gather, so closing here needs no new entry point of
   this layer (the replay recorder wraps plot already). A later write to the same
   path or another one opens again, in append mode, as convergence_csv does. */
static void convergence_csv_close(void)
{
    if (s_conv_fp != NULL) fclose(s_conv_fp);
    s_conv_fp = NULL;
    s_conv_path[0] = '\0';
    s_conv_failed = 0;
}

/* <logfile> 0 in <run> switches the per-rank logfile_id<N> off and nothing else.
   The logfile is the expensive output: every rank appends to it several times
   per iteration, including a dump of its whole population, and h5out_end then
   embeds the text in results.h5 as /worker_N/log. A 3-hour 6-rank COSHADE run
   on AMIGO B4 wrote 520 MB of logfiles and a 525 MB results.h5 that holds 1 MB
   of data. With it off, <hdf5_output>/<json_output> still produce the
   convergence curves, the best point and the CSVs -- everything but the log
   text. Every one of the 43 call sites already treats a NULL handle as
   "logging is off", because that is what <output> 0 has always meant. */
static FILE *hpcopt_open_log(experiment_total *exp1)
{
    if (exp1 == NULL) return NULL;
    if (exp1[0].test.no_logfile) return NULL;
    return hpcopt_open_path((const char *) exp1[0].test.log_output);
}

/* Drops the trailing `cut` characters of `src` into `dst` (a buffer of `cap`).
 *
 * The two call sites below used memcpy(dst, src, strlen(src) - N) with no
 * checks. With <output>0</output> the library never runs initprintfile_, so
 * those paths are still NULL and strlen(NULL) segfaults -- which is what killed
 * the run here, in graphs_message, after the optimization had already finished.
 * And even with a valid path, any name shorter than N made strlen(src) - N wrap
 * around as size_t and turned the memcpy into a heap overflow. */
static void copy_without_suffix(char *dst, size_t cap, const char *src, size_t cut)
{
    size_t len;

    if (dst == NULL || cap == 0) return;
    dst[0] = '\0';
    if (src == NULL) return;
    len = strlen(src);
    if (len <= cut) return;
    len -= cut;
    if (len >= cap) len = cap - 1;
    memcpy(dst, src, len);
    dst[len] = '\0';
}

void printtranslationmassage() {
    printf("* TRANSLATION ENABLED: logarithmic space is enabled and there are negative values in the bounds\n");
}

void printganthyper_(void *exp1_, double *currenttime, int *code) {


    experiment_total *exp1;
    FILE *p3;


    exp1 = (experiment_total *) exp1_;

    if (exp1[0].test.output == 1) {
        /* The sequential branch of initprintfile_ fills log_output and
           result_output and stops, so hyper_log is never written on that path.
           Handing an unwritten pointer to fopen is not a failed open, it is
           undefined behaviour -- and with the struct now zeroed it is a NULL. */
        if (exp1[0].test.hyper_log == NULL) return;
        p3 = fopen((char *) exp1[0].test.hyper_log, "a");
        if (p3 == NULL) return;

        /* %d, not %ld: `code` is an int*. A 32-bit argument read back
           through a 64-bit conversion is undefined -- it survives here
           only because the caller happens to leave the upper half of
           the register clear. The text printed is the same. */
        fprintf(p3, "%.20lf,%d\n", *currenttime, *code);

        fclose(p3);
        p3 = NULL;
    }

}


void printsolution_(void *exp1_, double *xbest, double *fbest) {


    experiment_total *exp1;
    output_struct *output;
    FILE *p3;
    int i;

    exp1 = (experiment_total *) exp1_;
    output = exp1->output;

    if (exp1[0].test.output == 1) {

        p3 = hpcopt_open_log(exp1);
            if (p3 == NULL) return;

            fprintf(p3, "SOLUTION[%d] - fx = %0.15f\n", exp1[0].execution.idp, *fbest );
            fprintf(p3, "XSOLUTION ");
            /* ONE conversion, ONE argument. The idp in front of xbest[i] had no
               %d to consume it, so %0.15f took the first floating-point vararg
               instead -- which on the x86-64 SysV ABI happens to be xbest[i],
               because integers and doubles travel in different register files.
               The line therefore looked correct and the defect was invisible in
               every output file this library has ever produced. It is still
               undefined behaviour, it is not true of every ABI, and it is what
               -Wformat reports here. The rank is already on the SOLUTION[%d]
               line above, so the argument goes rather than a %d being added. */
            for (i=0; i< exp1[0].test.bench.dim; ++i) {
                   if ( i != ( exp1[0].test.bench.dim - 1) ) {
                           fprintf(p3, "%0.15f, ", xbest[i]);
                   }
                   else {
                           fprintf(p3, "%0.15f", xbest[i]);
                   }
            }
            fprintf(p3, "\n");

            fclose(p3);
            p3 = NULL;
   }

}

// SOLUTION_HISTORY
void printsolutionuq_(void *exp1_, double *x, double *f) {

/*
experiment_total *exp1;
output_struct *output;
FILE *p3;
int i;

   exp1 = (experiment_total *) exp1_;
   output = exp1->output;
  
  if ( *f <= 2000.0 ) {
        if (exp1[0].test.output == 1) {

            p3 = hpcopt_open_log(exp1);
            if (p3 == NULL) return;

            fprintf(p3, "SOLUTION_HISTORY_%d, %0.15f, ", exp1[0].execution.idp, *f );
            for (i=0; i< exp1[0].test.bench.dim; ++i) {
                      if ( i != ( exp1[0].test.bench.dim - 1) ) {
                                 fprintf(p3, "%0.15f, ", x[i]);
                      }
                      else {
                                fprintf(p3, "%0.15f", x[i]);
                      }
            }
            fprintf(p3, "\n");
            fclose(p3);
            p3 = NULL;

      }
  }
*/
}

void updateresultsandprint2_(void *exp1_, void *result_, void *output_, void *local_s_, double *totaltime, long *evaluation,
        int *D, double *xbest, double *best, int *idp, int *NPROC ) {
    int i, indexvector;
    double auxbest;
    result_solver *result;
    output_struct *output;
    local_solver *local_s;
    experiment_total *exp1;
    double st3;
    double *vectorbestx,*vectorbest,*bestglobalx,bestglobal;

    st3 = 0.0;
    exp1 = (experiment_total *) exp1_;
    result = (result_solver *) result_;
    output = (output_struct *) output_;
    local_s = (local_solver *) local_s_;
    double totalL, sucessL;



#ifdef MPI2
    MPI_Barrier(MPI_COMM_WORLD);
    MPI_Reduce(&(local_s->total_local), &totalL, 1, MPI_DOUBLE, MPI_SUM, 0, exp1->execution.topology.comunicator);
    MPI_Reduce(&(local_s->sucess_local), &sucessL, 1, MPI_DOUBLE, MPI_SUM, 0, exp1->execution.topology.comunicator);
    MPI_Reduce(&(output->st3), &st3, 1, MPI_DOUBLE, MPI_SUM, 0, exp1->execution.topology.comunicator);

    if (*idp == 0) {
            local_s->total_local = totalL / (double) *NPROC;
           local_s->sucess_local = sucessL/ (double) *NPROC;
            output->st3 = st3 / (double) *NPROC;
    }

    MPI_Bcast(&(local_s->total_local), 1, MPI_DOUBLE, 0, exp1->execution.topology.comunicator);
    MPI_Bcast(&(local_s->sucess_local), 1, MPI_DOUBLE, 0, exp1->execution.topology.comunicator);
    MPI_Bcast(&(output->st3), 1, MPI_DOUBLE, 0, exp1->execution.topology.comunicator);

    vectorbestx = (double *) malloc(*NPROC*(*D)*sizeof(double));
    vectorbest = (double *) malloc(*NPROC*sizeof(double));
    bestglobalx = (double *) malloc((*D)*sizeof(double));
    MPI_Gather(xbest,*D,MPI_DOUBLE,vectorbestx,*D,MPI_DOUBLE,0,exp1->execution.topology.comunicator);
    MPI_Gather(best,1,MPI_DOUBLE,vectorbest,1,MPI_DOUBLE,0,exp1->execution.topology.comunicator);

    if (*idp == 0) {
            auxbest = vectorbest[0];
            indexvector = 0;
            for (i=0;i<*NPROC;i++) {
                if ( vectorbest[i] < auxbest ) {
                    auxbest = vectorbest[i];
                    indexvector = i;
                }
            }

            bestglobal=auxbest;
            memmove(bestglobalx,&vectorbestx[indexvector*(*D)],*D*sizeof(double));
    }
        MPI_Barrier(MPI_COMM_WORLD);
        MPI_Bcast(bestglobalx, *D, MPI_DOUBLE, 0, exp1->execution.topology.comunicator);
        MPI_Bcast(&bestglobal, 1, MPI_DOUBLE, 0, exp1->execution.topology.comunicator);
        if ((*result).best_value >= bestglobal) {
            (*result).best_value = bestglobal;
        }
        (*result).time_value = (*result).time_value + *totaltime;
        (*result).eval_value = (*result).eval_value + *evaluation;

        print_end_file_(exp1,bestglobalx,&bestglobal,result);

        free(vectorbestx);
        vectorbestx=NULL;
        free(vectorbest  );
        vectorbest=NULL;
        free(bestglobalx  );
        bestglobalx=NULL;

        MPI_Barrier(MPI_COMM_WORLD);
#else

        (*result).time_value = (*result).time_value + *totaltime;
        (*result).eval_value = (*result).eval_value + *evaluation;

        print_end_file_(exp1,xbest,best,result);


        if ((*result).best_value >= *best) {
            (*result).best_value = *best;
        }
#endif
}


/**
 * @brief this procedure initialize the differents output files of the program.
 * @param exp1_ void pointer for the main struct experiment_total.
 * @param best fx value of the best solution of the processor up to now.
 * @param par binary parametter: 1 if the program is parallel, 0 in the 
 * opposite case.
 * @param idp identification of the parallel processor.
 * @param currenttime time spent from the beginning.
 * @param iterations current iterations of the solver.
 * @param master binary parametter: 1 if the processors is the master, 0 in the 
 * opposite case.
 */
void initprintfile_(void *exp1_, double *best, int *par, int *idp,
                    double *currenttime, long *evals, int *master)
{
    experiment_total *exp1  = (experiment_total *) exp1_;
    output_struct    *output = exp1->output;
    FILE *p3 = NULL, *p4 = NULL, *p5 = NULL, *p6 = NULL, *p7 = NULL;

    output->st3    = 0.0;
    output->point1 = *currenttime;

    if (exp1[0].test.output != 1) return;

    output->oldbest = *best;

    if (*par == 0) {
        /* ── Sequential (non-parallel) run ── */
        exp1[0].test.log_output    = (char *) calloc(500, sizeof(char));
        /* result_output is NOT allocated here any more. See the parallel branch
           below for why the field is dead. */

        /* output_graph is calloc(1000) (structure_paralleltestbed.c:202) and so
           is temp, so a directory near 999 characters made the unbounded
           sprintf below write about 1021 bytes into 1000 -- the same heap
           overflow pattern as the plot_file_cess one. The parallel branch had
           already been converted to snprintf; this one had not. Lustre paths
           under a deep output directory get there. */
        char *temp = (char *) calloc(1000, sizeof(char));
        if (temp == NULL) return;
        snprintf(temp, 1000, "%s", exp1[0].test.output_graph);
        snprintf(exp1[0].test.output_graph, 1000, "%s/convergence_id%d.csv", temp, *idp);
        snprintf(exp1[0].test.log_output,   500,  "%s/logfile_id%d",        temp, *idp);
        free(temp);

        p3 = convergence_csv(exp1[0].test.output_graph);   /* kept open: see convergence_csv */

    } else {
        /* ── Parallel run ── */
        if (exp1[0].execution.initpath == 1) {
            exp1[0].execution.initpath = 0;

            exp1[0].test.log_output       = (char *) calloc(1024, sizeof(char));
            exp1[0].test.log_percentage   = (char *) calloc(1024, sizeof(char));
            exp1[0].test.output_gant_log  = (char *) calloc(1024, sizeof(char));
            exp1[0].test.hyper_log        = (char *) calloc(1024, sizeof(char));
            /* test.result_output IS DEAD. It was allocated here and in the
               sequential branch above, filled with "<rundir>/result" two lines
               down, freed in the per-run reset of main_file.c and again in
               destroyexp -- and never opened, never written and never read, by
               anything in this tree. A grep for the field finds the struct
               declaration, those allocations, that one snprintf and the two
               frees, and nothing else. The file it names has never existed, so
               h5out_drop_detail_files deliberately leaves `result` alone.
               The allocation and the snprintf go; the field and its two
               NULL-guarded frees stay, because the struct layout is shared,
               byte for byte, with the separately built PEtab benchmark library
               (benchmarks/systemsBiology/lib_cell_cycle_petab, which carries
               its own copy of this header) and removing a member here would
               desync the two. The pointer is now NULL for the whole run, which
               is what the frees already expect. */

            char *temp = (char *) calloc(1000, sizeof(char));
            strcpy(temp, exp1[0].test.output_graph);

            snprintf(exp1[0].test.log_output, 1024, "%s/logfile_id%d",         temp, *idp);
            snprintf(exp1[0].test.output_gant_log, 1024, "%s/gantt_id%d.csv",       temp, *idp);
            snprintf(exp1[0].test.hyper_log, 1024, "%s/hyper_gantt_id%d.csv", temp, *idp);

            if (*idp == 0)
                snprintf(exp1[0].test.log_percentage, 1024,
                        "%s/percentage_id%d.csv", temp, *idp);

            if (*master != 1 || *idp != 0)
                snprintf(exp1[0].test.output_graph, 1000,
                        "%s/convergence_id%d.csv", temp, *idp);

            free(temp);
        }

        p3 = convergence_csv(exp1[0].test.output_graph);   /* kept open: see convergence_csv */
        p4 = hpcopt_open_log(exp1);
        p5 = hpcopt_open_path((const char *) exp1[0].test.log_percentage);
        /* NO EARLY RETURN HERE, unlike the single-file log routines below.
           This function opens five files and every use of them further down is
           already NULL-guarded, with all five initialised to NULL. Returning on
           the first one that fails to open skipped the rest -- and
           log_percentage is only ever filled for idp 0, so on every slave p5
           came back NULL and the convergence and gantt headers were never
           written. Introduced in 99b196f and caught by comparing a fresh
           convergence_id1.csv against one from before that commit: the
           "Time,BestFx,N_evals,..." line had disappeared. */
        /* ASK BEFORE HANDING THESE OVER. fopen(NULL) is undefined behaviour,
           not a failed open that comes back NULL, and both pointers really are
           NULL on live paths: the per-run reset in main_file.c frees them and
           sets them to NULL between the runs of a BBOB sweep, and the
           sequential branch above never fills either of them. The window only
           closes again at the calloc a few lines up, which this branch reaches
           only while initpath == 1. printganthyper_ already guards hyper_log
           this way for the same reason. */
        p6 = (exp1[0].test.output_gant_log != NULL)
             ? fopen(exp1[0].test.output_gant_log, "a") : NULL;
        p7 = (exp1[0].test.hyper_log != NULL)
             ? fopen(exp1[0].test.hyper_log,       "a") : NULL;
    }

    /* ── Write header to the convergence file ── */
    if (*master == 1 && *idp == 0) {
        /* master with idp==0: convergence file is not written */
    } else if (p3 != NULL) {
        fprintf(p3, "Time,BestFx,N_evals,N_Call_Local_solver,N_Migration\n");
        fprintf(p3, "%.20lf,%.20lf,%ld,0,0\n", *currenttime, *best, *evals);
        fflush(p3);  p3 = NULL;   /* kept open (convergence_csv); flushed, as every row */
    }

#ifdef MPI2
    if (*idp == 0 && p5 != NULL) {
        fprintf(p5, "Time,BestFx,Percentage\n");
        fclose(p5);  p5 = NULL;
    }
    if (p6 != NULL) { fprintf(p6, "Time,State\n");       fclose(p6);  p6 = NULL; }
    if (p7 != NULL) { fprintf(p7, "Time,Metaheuristic\n"); fclose(p7);  p7 = NULL; }
    if (p4 != NULL) { fclose(p4);  p4 = NULL; }
#endif
}



void printcombine_(void *exp1_, int *option, double *time) {

    experiment_total *exp1;
    exp1 = (experiment_total *) exp1_;
    FILE *p3;

    if (exp1[0].test.output == 1) {

        p3 = hpcopt_open_log(exp1);
        if (p3 == NULL) return;   /* logging disabled (output=0) */

	if (*option==1) {
        fprintf(p3, "\tID[%d] - COMBINE_M ESS - %lf\n",   exp1[0].execution.idp, *time);
	} else {
        fprintf(p3, "\tID[%d] - COMBINE_M DE  - %lf\n",   exp1[0].execution.idp, *time);	
	}
        fclose(p3);
        p3 = NULL;
    }

}


/**
 * @brief print current results in the logfile
 * @param exp1_ void pointer for the main struct experiment_total.
 * @param best fx value of the best solution of the processor up to now.
 * @param par binary parametter: 1 if the program is parallel, 0 in the 
 * opposite case.
 * @param evaluation_local  function evaluations spent by the processor up to 
 * now.
 * @param currenttime time spent from the beginning.
 */
void printiterationcesslog_(void *exp1_,  double *best, long *evaluation_local, double *currenttime,
        int *ite) {


    experiment_total *exp1;
    output_struct *output;
    FILE *p3;


    exp1 = (experiment_total *) exp1_;
    output = exp1->output;

    if (exp1[0].test.output == 1) {

        p3 = hpcopt_open_log(exp1);
        if (p3 == NULL) return;

        fprintf(p3, "ID[%d] - Iteration: %d NFunEvals: %ld Bestf: %lf CURRENT TIME: %lf s\n",exp1[0].execution.idp, *ite, *evaluation_local,*best, *currenttime );

        fclose(p3);
        p3 = NULL;
    }

}


void printdescartsolution_(void *exp1_,  double *fpen, int  *idp) {
    experiment_total *exp1;
    exp1 = (experiment_total *) exp1_;
    FILE *p3;

    if (exp1[0].test.output == 1) {
        p3 = hpcopt_open_log(exp1);
        if (p3 == NULL) return;
        fprintf(p3, "\tID[%d] - RECEPTION - discart solution  %lf from %d processor in reception subroutine\n", exp1[0].execution.idp, *fpen, *idp );
        fclose(p3);
        p3 = NULL;
    }
}



void printinititeration_(void *exp1_,  int *iter, double *cputime3) {
    experiment_total *exp1;
    FILE *p3;


    exp1 = (experiment_total *) exp1_;

    if (exp1[0].test.output == 1) {
        p3 = hpcopt_open_log(exp1);
        if (p3 == NULL) return;
        fprintf(p3, "\n+++ID[%d] --- INIT ITERATION %d - CURRENT TIME: %lf s\n",exp1[0].execution.idp, *iter+1,  *cputime3 );

        fclose(p3);
        p3 = NULL;
    }

}

void printlsinitlog_(void *exp1_, double *best ) {


    experiment_total *exp1;
    exp1 = (experiment_total *) exp1_;
    FILE *p3;

    if (exp1[0].test.output == 1) {

        p3 = hpcopt_open_log(exp1);
        if (p3 == NULL) return;

        fprintf(p3, "\tID[%d] - LOCAL SOLVER - Call local solver: Initial point function value: [%lf] \n", exp1[0].execution.idp, *best );

        fclose(p3);
        p3 = NULL;
    }

}

void printlocalsolverinsert_(void *exp1_, double *valor, double *localmatrix, int *sizelocal, int *exito, double *comp1, double *comp2 ) {
    experiment_total *exp1;
    exp1 = (experiment_total *) exp1_;
    FILE *p3;
    int i;

    if (exp1[0].test.output == 1) {

        p3 = hpcopt_open_log(exp1);
        if (p3 == NULL) return;
        if (*exito == 0) {
	  fprintf(p3, "\tID[%d] - LOCAL SOLVER - Point %lf is NOT put in refset. [NEW %lf compare with OLD %lf]. It is near to the set LOCAL_SOLVER_TABU_LIST : [ ", exp1[0].execution.idp, *valor, *comp1, *comp2 );
//          for (i=0;i<*sizelocal;i++){
//		fprintf(p3," %lf ", localmatrix[i] );
//	  }      
	  fprintf(p3,"***]\n");
	} else {
          fprintf(p3, "\tID[%d] - LOCAL SOLVER - Point %lf is put in refset. [NEW %lf compare with OLD %lf]. LOCAL_SOLVER_TABU_LIST :  [ ", exp1[0].execution.idp, *valor, *comp1, *comp2);
//          for (i=0;i<*sizelocal;i++){
//                fprintf(p3," %lf ", localmatrix[i] );
//          }
          fprintf(p3,"***]\n");	
        }

        fclose(p3);
        p3 = NULL;
    }

}

void printinitlocalsolverinsert_(void *exp1_, double *valor, double *localmatrix, int *sizelocal ) {
    experiment_total *exp1;
    exp1 = (experiment_total *) exp1_;
    FILE *p3;
    int i;

    if (exp1[0].test.output == 1) {

        p3 = hpcopt_open_log(exp1);
        if (p3 == NULL) return;
        fprintf(p3, "\tID[%d] - LOCAL SOLVER - Init point X0 %lf is put in INITIAL_POINTS_TABU_LIST : [ ", exp1[0].execution.idp, *valor );
//        for (i=0;i<*sizelocal;i++){
//                fprintf(p3," %lf ", localmatrix[i] );
//        }
        fprintf(p3,"***]\n");
         

        fclose(p3);
        p3 = NULL;
    }

}

void printlsendlog_(void *exp1_, double *best, double *currenttime, long *evals ) {


    experiment_total *exp1;
    exp1 = (experiment_total *) exp1_;
    FILE *p3;

    if (exp1[0].test.output == 1) {

        p3 = hpcopt_open_log(exp1);
        if (p3 == NULL) return;

        fprintf(p3, "\tID[%d] - LOCAL SOLVER - OUTPUT: Local solution function value: [%lf] - %lf seconds spent in local solver - %ld evals \n",exp1[0].execution.idp,*best, *currenttime, *evals );

        fclose(p3);
        p3 = NULL;
    }

}

void printadaptation_(void *exp1_, double *balance, int *dim, int *counter, double *time,
                      int *gsolver, int *mt_str, int *size_dim_de, double *de_f, double *de_cr) {


    experiment_total *exp1;
    exp1 = (experiment_total *) exp1_;
    FILE *p3;

    if (exp1[0].test.output == 1) {

        p3 = hpcopt_open_log(exp1);
        if (p3 == NULL) return;   /* logging disabled (output=0) */

        fprintf(p3, "\tID[%d] - ADAPTING THREAD -- new balance %lf, new size of refset %d, new ncounter %d - TIME[%lf] gsolver=%d size_dim_de=%d de_f=%.17g de_cr=%.17g mt_str=%d\n",
                exp1[0].execution.idp,  *balance, *dim, *counter, *time, *gsolver, *size_dim_de, *de_f, *de_cr, *mt_str );

        fclose(p3);
        p3 = NULL;
    }

}

void printadaptationslave_(void *exp1_, int *recp, int *send, long *diff_evals, double *time) {


    experiment_total *exp1;
    exp1 = (experiment_total *) exp1_;
    FILE *p3;

    if (exp1[0].test.output == 1) {

        p3 = hpcopt_open_log(exp1);
        if (p3 == NULL) return;   /* logging disabled (output=0) */

        fprintf(p3, "\tID[%d] - SEND ADAPTING SIGNAL TO MASTER -- recv sol %d send sol %d diff-evals %ld - TIME[%lf]\n",
                exp1[0].execution.idp,  *recp, *send, *diff_evals, *time );

        fclose(p3);
        p3 = NULL;
    }

}

void printadaptationmaster_(void *exp1_, int *origin, int *dest, double *balance, int *dim, int *counter, int *accept, int *adap, double *time,
                            int *gsolver, int *size_dim_de, double *de_f, double *de_cr, int *mt_str) {


    experiment_total *exp1;
    exp1 = (experiment_total *) exp1_;
    FILE *p3;

    if (exp1[0].test.output == 1) {

        p3 = hpcopt_open_log(exp1);
        if (p3 == NULL) return;   /* logging disabled (output=0) */
        if (*accept == 1) {
	    if (*adap == 1) {
            fprintf(p3, "\tID[%d] - SEND ADAPTING THREAD %d [RECV>SEND] -- new balance %lf, new size of refset %d, new ncounter %d [best id %d] [ACCEPT] - TIME[%lf] gsolver=%d size_dim_de=%d de_f=%.17g de_cr=%.17g mt_str=%d\n",
                exp1[0].execution.idp,  *origin, *balance, *dim, *counter, *dest, *time, *gsolver, *size_dim_de, *de_f, *de_cr, *mt_str );
	    }
            if (*adap == 2) {
            fprintf(p3, "\tID[%d] - SEND ADAPTING THREAD %d [MAXEVALSx2] -- new balance %lf, new size of refset %d, new ncounter %d [best id %d] [ACCEPT] - TIME[%lf] gsolver=%d size_dim_de=%d de_f=%.17g de_cr=%.17g mt_str=%d\n",
                exp1[0].execution.idp,  *origin, *balance, *dim, *counter, *dest, *time, *gsolver, *size_dim_de, *de_f, *de_cr, *mt_str );
            }
            if (*adap == 3) {
            fprintf(p3, "\tID[%d] - SEND ADAPTING THREAD %d [MAXEVALS&SEND=0] -- new balance %lf, new size of refset %d, new ncounter %d [best id %d] [ACCEPT] - TIME[%lf] gsolver=%d size_dim_de=%d de_f=%.17g de_cr=%.17g mt_str=%d\n",
                exp1[0].execution.idp,  *origin, *balance, *dim, *counter, *dest, *time, *gsolver, *size_dim_de, *de_f, *de_cr, *mt_str );
            }

        } else {
            fprintf(p3, "\tID[%d] - SEND ADAPTING THREAD %d  -- new balance %lf, new size of refset %d, new ncounter %d [best id %d] [REJECT] - TIME[%lf] gsolver=%d size_dim_de=%d de_f=%.17g de_cr=%.17g mt_str=%d\n",
                exp1[0].execution.idp,  *origin, *balance, *dim, *counter, *dest, *time, *gsolver, *size_dim_de, *de_f, *de_cr, *mt_str );            
        }
        fclose(p3);
        p3 = NULL;
    }

}


/* -- COSHADE telemetry (task 9) ---------------------------------------------
 * Three log lines and the records behind the /settings and /reception groups
 * of results.h5 and results.json. Same shape as printadaptationmaster_ above:
 * the logfile line is written only with <output>1</output>, and the numbers
 * are ids, never names -- the name table lives in coshade_profiles.f90 and
 * this side is not going to grow a second copy of it that can drift.
 *
 * THE RECORD IS NOT GUARDED BY output. The two output groups are the machine
 * readable half of this telemetry and they have to be there whether or not
 * the human-readable logfile is; and the settings draw happens before
 * initprintfile_ has run, so log_output is still NULL on the first call and
 * hpcopt_open_log answers NULL. Recording first is what makes that first row
 * survive. */
void printcoshadeadapt_(void *exp1_, int *requester, int *source, int *action, int *accept,
                        int *config_id, int *profile, int *solver_a, int *solver_b, double *time)
{
    experiment_total *exp1 = (experiment_total *) exp1_;
    FILE *p3;

    if (exp1[0].test.output == 1) {
        p3 = hpcopt_open_log(exp1);
        if (p3 != NULL) {
            fprintf(p3, "\tID[%d] - COSHADE ADAPT worker %d action %d source %d accept %d config %d profile %d solvers %d/%d - TIME[%lf]\n",
                    exp1[0].execution.idp, *requester, *action, *source, *accept,
                    *config_id, *profile, *solver_a, *solver_b, *time);
            fclose(p3);
        }
    }
    /* The hyper-gantt row is the ADOPTED action, so only an accepted decision
       produces one; a refusal (action 4) changes nothing on the worker. */
    if (*accept == 1) printganthyper_(exp1_, time, action);
    /* EXACTLY THIS LINE, unchanged: block 1cc of the login-node suite greps
       for "COSHADE adapt: worker=" and reads the five fields off it. */
    printf("COSHADE adapt: worker=%d action=%d source=%d accept=%d config=%d\n",
           *requester, *action, *source, *accept, *config_id);
}

/* buf12 is the 12-double settings message (coshade_settings_pack): balance,
   n2, n1, local_max_evals, bound_rule, solver_a, solver_b, profile, config_id,
   accept and the two reserved slots -- the first of which the master now packs
   with the action it chose, which is what `branch` echoes here. */
void printcoshadesettings_(void *exp1_, int *iter, double *time, int *branch, double *buf12)
{
    experiment_total *exp1 = (experiment_total *) exp1_;
    FILE *p3;

    coshaderecordsettings_(exp1_, iter, time, branch, buf12);

    if (exp1[0].test.output == 1) {
        p3 = hpcopt_open_log(exp1);
        if (p3 != NULL) {
            fprintf(p3, "\tID[%d] - COSHADE SETTINGS iter %d branch %d balance %.17g n2 %d n1 %d local_max_evals %d bound_rule %d solvers %d/%d profile %d config %d - TIME[%lf]\n",
                    exp1[0].execution.idp, *iter, *branch, buf12[0],
                    (int) buf12[1], (int) buf12[2], (int) buf12[3], (int) buf12[4],
                    (int) buf12[5], (int) buf12[6], (int) buf12[7], (int) buf12[8], *time);
            fclose(p3);
        }
    }
}

void printcoshadereception_(void *exp1_, int *lineage, int *worst, int *discard, int *sent)
{
    experiment_total *exp1 = (experiment_total *) exp1_;
    FILE *p3;

    coshaderecordreception_(exp1_, lineage, worst, discard, sent);

    if (exp1[0].test.output == 1) {
        p3 = hpcopt_open_log(exp1);
        if (p3 != NULL) {
            fprintf(p3, "\tID[%d] - COSHADE RECEPTION lineage %d worst %d discard %d sent %d\n",
                    exp1[0].execution.idp, *lineage, *worst, *discard, *sent);
            fclose(p3);
        }
    }
}

void printadaptationscores_(void *exp1_, double *scores, int *NPROC) {


    experiment_total *exp1;
    exp1 = (experiment_total *) exp1_;
    FILE *p3;
    int i;

    if (exp1[0].test.output == 1) {

        p3 = hpcopt_open_log(exp1);
        if (p3 == NULL) return;   /* logging disabled (output=0) */
            
        fprintf(p3, "\tID[%d] - ADAPTING SCORES:  ", exp1[0].execution.idp );
	for (i=0;i<*NPROC;i++) {
		fprintf(p3, " proc(%d)= %lf ",i+1,scores[i]);	
	}
	fprintf(p3, "\n");

        fclose(p3);
        p3 = NULL;
    }

}

void printdesadaptationmaster_(void *exp1_, int *origin, int *dest, double *balance, int *dim, int *counter, double *time,
                               int *gsolver, int *size_dim_de, double *de_f, double *de_cr, int *mt_str) {


    experiment_total *exp1;
    exp1 = (experiment_total *) exp1_;
    FILE *p3;

    if (exp1[0].test.output == 1) {

        p3 = hpcopt_open_log(exp1);
        if (p3 == NULL) return;   /* logging disabled (output=0) */

        fprintf(p3, "\tID[%d] - SEND (DES)ADAPTING THREAD %d  -- new balance %lf, new size of refset %d, new ncounter %d [best id %d] - TIME[%lf] gsolver=%d size_dim_de=%d de_f=%.17g de_cr=%.17g mt_str=%d\n",
                exp1[0].execution.idp,  *origin, *balance, *dim, *counter, *dest, *time, *gsolver, *size_dim_de, *de_f, *de_cr, *mt_str );

        fclose(p3);
        p3 = NULL;
    }

}

#ifdef MPI2
/**
 * @brief this function prints in the logfile a summary about the configuration
 *  and the contribution of the different slaves.
 * @param exp1_ void pointer for the main struct experiment_total.
 * @param vector this vector contains the contributions of each processor.
 * @param size this variable represents the number of the slaves of the system.
 * @param masterslave binary parametter: 1 if the program has a master-slave
 * scheme, 0 in the opposite case.
 * @param dim_refset dimension of the Reference Set
 * @param n2 iteration to enter in the local solver.
 * @param balance balance variable used to select the solution to enter in the 
 * local solver.
 */
void printmasterocurrencesend_(void *exp1_, int *vector, int  *size, int *masterslave, int *dim_refset, int *n2, double *balance ) {
    experiment_total *exp1;
    exp1 = (experiment_total *) exp1_;
    FILE *p3;
    int i, cont;
    int *n2_vector;
    int *dim_refset_vector;
    double *balance_vector;
    int sizelocal;

	
    n2_vector = (int *) malloc(*size*sizeof(int));
    dim_refset_vector = (int *) malloc(*size*sizeof(int));
    balance_vector = (double *) malloc(*size*sizeof(double));

    sizelocal=1;
    cooperativegathertelementint_(exp1, dim_refset, &sizelocal, dim_refset_vector);
    cooperativegathertelementint_(exp1, n2, &sizelocal, n2_vector);
    cooperativegathertelement_(exp1, balance, &sizelocal, balance_vector);

    if ( exp1[0].execution.idp == 0 ) { 

    	if (exp1[0].test.output == 1) {
        	p3 = hpcopt_open_log(exp1);
        	if (p3 == NULL) return;
        	fprintf(p3, "\nID[%d] - MASTER :  contributions of solutions per procesor \n", exp1[0].execution.idp  );
		for ( i=0; i<*size-1; i++ ) {
			if (*masterslave == 1 ) cont = i + 1;
			else cont = i;
			fprintf(p3, "\tPROCESOR %d ---> %d submitted solutions\n",cont, vector[cont] );
		}

        	fprintf(p3, "\n\n" );

		for ( i=0; i<*size-1; i++ ) {
        		if (*masterslave == 1 ) cont=i+1;
			else cont=0;
			fprintf(p3, "\tCONFIGURATION PROCESOR %d", cont);
			fprintf(p3, " --- DIM_REFSET %d   ITERATIONS BEFORE TO ENTER IN LOCAL SOLVER %d   BALANCE %lf\n", dim_refset_vector[cont], n2_vector[cont], balance_vector[cont]  );
		}

	        fclose(p3);
	        p3 = NULL;
    	}
    }
	
    free(n2_vector);
    free(dim_refset_vector);
    free(balance_vector);

}
#endif

void printputmasterlog_(void *exp1_, double *fpen, double *time, int *id ) {
    experiment_total *exp1;
    exp1 = (experiment_total *) exp1_;
    FILE *p3;

    if (exp1[0].test.output == 1) {
        p3 = hpcopt_open_log(exp1);
        if (p3 == NULL) return;
        fprintf(p3, "\tID[%d] - MASTER - the new data %lf (from processor %d) is put in the slaves  --- CURRENT TIME %lf \n", exp1[0].execution.idp, *fpen, *id, *time  );
        fclose(p3);
        p3 = NULL;
    }

}

void printputcheckmasterlog_(void *exp1_, double *new, double *old ) {
    experiment_total *exp1;
    exp1 = (experiment_total *) exp1_;
    FILE *p3;

    if (exp1[0].test.output == 1) {
        p3 = hpcopt_open_log(exp1);
        if (p3 == NULL) return;
        fprintf(p3, "ID[%d] - MASTER -check if new value %lf is better than %lf \n", exp1[0].execution.idp, *new, *old  );
        fclose(p3);
        p3 = NULL;
    }

}

void printreturnselectsolution_(void *exp1_,  double *fpen, double *oldvalue, double *currenttime, int *idp ) {
    experiment_total *exp1;
    exp1 = (experiment_total *) exp1_;
    FILE *p3;

    if (exp1[0].test.output == 1) {
        p3 = hpcopt_open_log(exp1);
        if (p3 == NULL) return;
        fprintf(p3, "ID[%d] - RECEPTION - New solution chooses in reception  %lf from %d processor compares with current best %lf --- CURRENT TIME %lf \n", exp1[0].execution.idp, *fpen, *idp, *oldvalue, *currenttime  );
        fclose(p3);
        p3 = NULL;
    }

}

void printcheckvtr_(void *exp1_,  double *best, long *evals,  double *currenttime, double *vtr ) {
    experiment_total *exp1;
    exp1 = (experiment_total *) exp1_;
    FILE *p3;

    /* A non-evaluable incumbent has reached nothing. jfprint is a one-shot
       latch, so announcing the target on a garbage best also meant the real
       announcement, if one ever came, was suppressed. */
    if (hpcopt_evaluation_failed(*best)) return;

    if ((exp1[0].test.VTR >= *best)  &&  ( exp1[0].test.jfprint == 0)) {
        *vtr = *currenttime;
        exp1[0].test.jfprint = 1;
        /* On screen first. This used to sit after the logfile was opened and
           after the early return when it could not be, so with output=0 the
           notice was lost from both places -- and jfprint above has already
           been set, so it never comes round again. */
        printf("[SLAVE ID=%d] fx = %.10lf < VTR =%.10lf -- CURRENT TIME %lf s\n", 
                exp1[0].execution.idp,
                *best,
                exp1[0].test.VTR,
                *currenttime);
        p3 = hpcopt_open_log(exp1);
        if (p3 == NULL) return;
        
        fprintf(p3, "\nID[%d] - FJ OVERCOME - value %lf - evals %ld  --- CURRENT TIME %lf s\n", exp1[0].execution.idp, *best, *evals, *currenttime  );
        fclose(p3);
        p3 = NULL;
    }

}

void printrecvmasterlog_(void *exp1_,  double *fpen, double *oldvalue, double *currenttime, int *idp ) {
    experiment_total *exp1;
    exp1 = (experiment_total *) exp1_;
    FILE *p3;

    if (exp1[0].test.output == 1) {
        p3 = hpcopt_open_log(exp1);
        if (p3 == NULL) return;
        fprintf(p3, "\tID[%d] - MASTER - New solution received %lf from %d processor compares with current best %lf --- CURRENT TIME %lf s\n", exp1[0].execution.idp, *fpen, *idp, *oldvalue, *currenttime  );
        fclose(p3);
        p3 = NULL;
    }

}

void printputmasterendlog_(void *exp1_,  double *time, double *currenttime, double *valuecandidate, int *idp ) {
    experiment_total *exp1;
    exp1 = (experiment_total *) exp1_;
    FILE *p3;

    if (exp1[0].test.output == 1) {
        p3 = hpcopt_open_log(exp1);
        if (p3 == NULL) return;
        fprintf(p3, "ID[%d] - MASTER ACCEPT CANDIDATE FROM %d - fx candidate %lf - %lf seconds spent in the last put --- CURRENT TIME %lf s\n", exp1[0].execution.idp, *idp, *valuecandidate, *time, *currenttime  );
        fclose(p3);
        p3 = NULL;
    }

}

void printcooperative_(void *exp1_, int *cooperative, int *size, double *time, int *iter ) {
    experiment_total *exp1;
    exp1 = (experiment_total *) exp1_;
    FILE *p3;
    int i;

    if (exp1[0].test.output == 1) {
        p3 = hpcopt_open_log(exp1);
        if (p3 == NULL) return;
        fprintf(p3, "\tID[%d] - COOPERATIVE FLAG - Content of the cooperative flag iter %d - CURRENT TIME %lf s: \n", exp1[0].execution.idp, *iter, *time  );
        for (i=0;i<*size;i++) {
                fprintf(p3,"\t\t %d ", cooperative[i] );
                if (i%10 == 9) fprintf(p3,"\n");
        }
        if (i%10 != 0)  fprintf(p3,"\n");


        fclose(p3);
        p3 = NULL;
    }
}

void printrefset_(void *exp1_, double *refset, int *size, double *time, int *iter, int *index ) {
    experiment_total *exp1;
    exp1 = (experiment_total *) exp1_;
    FILE *p3;
    int i;
	
    if (exp1[0].test.output == 1) {
        p3 = hpcopt_open_log(exp1);
        if (p3 == NULL) return;
        fprintf(p3, "\tID[%d] - REFSET FVAL - Content of the Refset in the end of iteration %d - CURRENT TIME %lf s: \n", exp1[0].execution.idp, *iter, *time  );
	for (i=0;i<*size;i++) {
		fprintf(p3,"\t\t %lf ", refset[i] );
		if (i%10 == 9) fprintf(p3,"\n");
	}
	if (i%10 != 0)  fprintf(p3,"\n");
        fprintf(p3, "\tID[%d] - INDEX CHANGE COUNTER - end iteration %d - CURRENT TIME %lf s: \n", exp1[0].execution.idp, *iter,
                *time  );
	for (i=0;i<*size;i++) {
		fprintf(p3,"\t\t %d ", index[i] );
		if (i%10 == 9) fprintf(p3,"\n");
	}
	if (i%10 != 0)  fprintf(p3,"\n");        

	
        fclose(p3);
        p3 = NULL;
    }
}

void printrefsetinner_(void *exp1_, double *refset, int *size, double *balance ) {
    experiment_total *exp1;
    exp1 = (experiment_total *) exp1_;
    FILE *p3;
    int i;

    if (exp1[0].test.output == 1) {
        p3 = hpcopt_open_log(exp1);
        if (p3 == NULL) return;
        fprintf(p3, "\tID[%d] - REFSET FVAL (balance %lf)- Content of the Refset: \n", exp1[0].execution.idp, *balance );
        for (i=0;i<*size;i++) {
                fprintf(p3,"\t\t %lf ", refset[i] );
                if (i%10 == 9) fprintf(p3,"\n");
        }
        if (i%10 != 0)  fprintf(p3,"\n");


        fclose(p3);
        p3 = NULL;
    }
}

void printchilds_(void *exp1_, double *refset, double *childset, int *sizechild, int *childsetindex, int *childsetindex2 ) {
    experiment_total *exp1;
    exp1 = (experiment_total *) exp1_;
    FILE *p3;
    int i;

    if (exp1[0].test.output == 1) {
        p3 = hpcopt_open_log(exp1);
        if (p3 == NULL) return;
        fprintf(p3, "\tID[%d] - CHILDSET FVAL - Content of the childset: \n", exp1[0].execution.idp );
        for (i=0;i<*sizechild;i++) {
                fprintf(p3,"\t\t %lf (%d - %lf <> %d - %lf)\n", childset[i], childsetindex[i]-1, refset[childsetindex[i]-1], childsetindex2[i]-1, refset[childsetindex2[i]-1] );
        }
        if (i%10 != 0)  fprintf(p3,"\n");


        fclose(p3);
        p3 = NULL;
    }
}

void printenditeration_(void *exp1_ ) {
    experiment_total *exp1;
    exp1 = (experiment_total *) exp1_;
    FILE *p3;
    int i;
	
    if (exp1[0].test.output == 1) {
        p3 = hpcopt_open_log(exp1);
        if (p3 == NULL) return;
        
        fprintf(p3, "\n+++ID[%d] - END ITERATION\n\n\n",  exp1[0].execution.idp );
	
        fclose(p3);
        p3 = NULL;
    }
}

void printrestart_(void *exp1_,  double *time ) {
    experiment_total *exp1;
    exp1 = (experiment_total *) exp1_;
    FILE *p3;

    if (exp1[0].test.output == 1) {
        p3 = hpcopt_open_log(exp1);
        if (p3 == NULL) return;
        fprintf(p3, "\tID[%d] - RESTART SENT SIGNAL - CURRENT TIME %lf seconds\n", exp1[0].execution.idp, *time  );
        fclose(p3);
        p3 = NULL;
    }
}

void printrestartslave_(void *exp1_,  double *time ) {
    experiment_total *exp1;
    exp1 = (experiment_total *) exp1_;
    FILE *p3;

    if (exp1[0].test.output == 1) {
        p3 = hpcopt_open_log(exp1);
        if (p3 == NULL) return;
        fprintf(p3, "\tID[%d] - RESTART BEGINS - CURRENT TIME %lf seconds\n", exp1[0].execution.idp, *time  );
        fclose(p3);
        p3 = NULL;
    }
}

void printreplaceslavelog_(void *exp1_, double *fpen, double *time, int *position ) {
    experiment_total *exp1;
    exp1 = (experiment_total *) exp1_;
    FILE *p3;

    if (exp1[0].test.output == 1) {
        p3 = hpcopt_open_log(exp1);
        if (p3 == NULL) return;
        fprintf(p3, "\tID[%d] - RECEPTION - ACCEPTED -  received data is introduced in refset - %lf - in position %d --- CURRENT TIME %lf seconds\n", exp1[0].execution.idp, *fpen, *position, *time  );
        fclose(p3);
        p3 = NULL;
    }

}

void printreceivedslave_(void *exp1_, double *fpen, double *time ) {
    experiment_total *exp1;
    exp1 = (experiment_total *) exp1_;
    FILE *p3;

    if (exp1[0].test.output == 1) {
        p3 = hpcopt_open_log(exp1);
        if (p3 == NULL) return;
        fprintf(p3, "\tID[%d] - RECEPTION -   Candidate_from_Master %lf is received --- CURRENT TIME %lf sec\n", exp1[0].execution.idp, *fpen,  *time  );
        fclose(p3);
        p3 = NULL;
    }

}

void printdiscardreceivedslave_(void *exp1_, double *fpen, double *time, double *fbest ) {
    experiment_total *exp1;
    exp1 = (experiment_total *) exp1_;
    FILE *p3;

    if (exp1[0].test.output == 1) {
        p3 = hpcopt_open_log(exp1);
        if (p3 == NULL) return;
        fprintf(p3, "\tID[%d] - RECEPTION NOT ACCEPTED -   Candidate_from_Master %lf is discard : there is a better solution in REFSET %lf --- CURRENT TIME %lf sec\n", exp1[0].execution.idp, *fpen,  *fbest, *time  );
        fclose(p3);
        p3 = NULL;
    }

}

void printdiscardreceivedslave3_(void *exp1_, double *fpen, double *time, double *fbest ) {
    experiment_total *exp1;
    exp1 = (experiment_total *) exp1_;
    FILE *p3;

    if (exp1[0].test.output == 1) {
        p3 = hpcopt_open_log(exp1);
        if (p3 == NULL) return;
        fprintf(p3, "\tID[%d] - RECEPTION NOT ACCEPTED -   Candidate_from_Master %lf is discard : this solution is the same than the last sent %lf --- CURRENT TIME %lf sec\n", exp1[0].execution.idp, *fpen,  *fbest, *time  );
        fclose(p3);
        p3 = NULL;
    }

}

void printstuck_(void *exp1_, double *solution, int *ocurrence ) {
    experiment_total *exp1;
    exp1 = (experiment_total *) exp1_;
    FILE *p3;
    int i;

    if (exp1[0].test.output == 1) {
        p3 = hpcopt_open_log(exp1);
        if (p3 == NULL) return;
        fprintf(p3, "\tID[%d] - RESTART SOLUTION --> %lf - iterations without changes --> %d \n", 
                exp1[0].execution.idp, *solution, *ocurrence  );

        fclose(p3);
        p3 = NULL;
    }
}

void printdiscardreceivedslave2_(void *exp1_, double *fpen, double *time, double *porc ) {
    experiment_total *exp1;
    exp1 = (experiment_total *) exp1_;
    FILE *p3;

    if (exp1[0].test.output == 1) {
        p3 = hpcopt_open_log(exp1);
        if (p3 == NULL) return;
        fprintf(p3, "\tID[%d] - RECEPTION NOT ACCEPTED -   Candidate_from_Master %lf is discard - it does not improve enough (%lf) --- CURRENT TIME %lf sec\n", exp1[0].execution.idp, *fpen, *porc, *time  );
        fclose(p3);
        p3 = NULL;
    }

}

void printcomparenewsolutionslavelog_(void *exp1_, double *new, double *old, double *dist, double *time, double *th ) {
    experiment_total *exp1;
    exp1 = (experiment_total *) exp1_;
    FILE *p3;

    if (exp1[0].test.output == 1) {
        p3 = hpcopt_open_log(exp1);
        if (p3 == NULL) return;
        fprintf(p3, "\tID[%d] - CHECK TO SEND  - compared BKS_S %lf with BKS_M %lf ---> improving %lf %% (threshold %lf) -- CURRENT TIME %lf s\n", 
		exp1[0].execution.idp, *new, *old, *dist, *th, *time  );
        fclose(p3);
        p3 = NULL;
    }

}

void printreceptioncompare_(void *exp1_, double *new, double *old, double *dist, double *time, double *maxthreshold ) {
    experiment_total *exp1;
    exp1 = (experiment_total *) exp1_;
    FILE *p3;

    if (exp1[0].test.output == 1) {
        p3 = hpcopt_open_log(exp1);
        if (p3 == NULL) return;
        fprintf(p3, "\tID[%d] - COMPARATION SOLUTIONS IN RECEPTION - compared candidate value %lf with fbest value %lf ---> improving %lf %% (min %lf%%) -- CURRENT TIME %lf s\n", 
		exp1[0].execution.idp, *new, *old, *dist, *maxthreshold, *time  );
        fclose(p3);
        p3 = NULL;
    }

}

void printcomparenewsolutionmasterlog_(void *exp1_, double *new, double *old, double *dist, double *time, double *maxthreshold ) {
    experiment_total *exp1;
    exp1 = (experiment_total *) exp1_;
    FILE *p3;

    if (exp1[0].test.output == 1) {
        p3 = hpcopt_open_log(exp1);
        if (p3 == NULL) return;
        fprintf(p3, "\tID[%d] - COMPARATION SOLUTIONS - compared candidate value %lf with best know value %lf ---> improving %lf %% (min %lf%%) -- CURRENT TIME %lf s\n", 
		exp1[0].execution.idp, *new, *old, *dist, *maxthreshold, *time  );
        fclose(p3);
        p3 = NULL;
    }

}

void printfinalsendslavelog_(void *exp1_, double *new, double *time ) {
    experiment_total *exp1;
    exp1 = (experiment_total *) exp1_;
    FILE *p3;

    if (exp1[0].test.output == 1) {
        p3 = hpcopt_open_log(exp1);
        if (p3 == NULL) return;
        fprintf(p3, "\n\tID[%d] - ASYNCH SEND - slave final send ---> %lf -- CURRENT TIME %lf seconds\n", 
		exp1[0].execution.idp, *new, *time  );
        fclose(p3);
        p3 = NULL;
    }

}



/**
 * @brief print iteration in output files. This files are used to generate the
 * final Matlab graphs.
 * @param exp1_ void pointer for the main struct experiment_total.
 * @param k iteration spent from the beginning.
 * @param best best solution up to now.
 * @param evaluation_local function evaluations spent by the processor up to 
 * now.
 * @param currenttime  time spent from the beginning.
 */
void printiteration_(void *exp1_, int *k, double *best, long *evaluation_local, double *currenttime) {

    /* Feed the HDF5 curve from here rather than from each method: only four of
       the ten ever called savehdf5point, so the other six produced an empty
       /convergence and no /best. No solution vector is available at this point;
       the methods that track one pass it separately, and savehdf5point keeps
       the two halves apart. Deliberately outside the test.output guard: with
       HPCOPT_HDF5=1 the curve is wanted even when no CSV is. */
    {
        experiment_total *he = (experiment_total *) exp1_;
        int hdim = he[0].test.bench.dim;
        savehdf5point_(exp1_, best, NULL, &hdim, evaluation_local, currenttime);
    }

    experiment_total *exp1;
    output_struct *output;
    FILE *p3;
        
    exp1 = (experiment_total *) exp1_;
    output = exp1->output;
    
    if (exp1[0].test.output == 1) {

        p3 = convergence_csv((char *) exp1[0].test.output_graph);   /* kept open */
        if (p3 == NULL) return;
  
        /* O5, AND THE ANSWER IS "NO DEFECT". The 2026-09-11 audit filed this
           `if` as an empty body -- a guard with no statement under it, so that
           convergence_id<N>.csv would carry its header and its first row and
           nothing else. It never has been: the fprintf below is the body, it
           is the body in output.c.bak, and it is the body in 8f65fbc, the
           commit that introduced the guard. Measured, rather than argued, on
           the gnu-seq build with inputs/TEMPLATE_BBOB.xml switched to
           ScatterSearch (the sequential build refuses saCeSS with ERROR[32]):
           50 data rows in 30 s with the target out of reach, and 2 with a
           target the run met -- header plus the first row is not what comes
           out either way.

           WHAT THE GUARD DOES, since it is not dead: output_stop latches at the
           first row that meets the VTR -- after that row is written, because
           the test above sets it -- and every later row is dropped. For a
           method that stops on the target the latch has nothing left to
           suppress. For one that keeps running (the target is not always a
           stopping criterion, and in the cooperative methods a rank goes on
           after another has met it) the CSV curve ends at the crossing while
           the run does not.

           AND THAT IS WHERE THE TWO OUTPUTS PART. savehdf5point_, a few lines
           up, has no such latch: it appends on any improvement. So after the
           VTR is met, "convergence" and /convergence keep growing while
           csv.convergence -- the same curve, embedded from this file into the
           same results.json and results.h5 -- stops. Both are faithful to what
           they record; they are not the same record. Not changed here: the CSV
           is read by the MATLAB scripts this library generates and by every
           campaign script written against it, and a curve that suddenly
           continues past the target is a change to all of them. It is written
           down so the next reader does not have to rediscover it. */
        if (*best < output->oldbest ) {	
            if ( exp1[0].test.output_stop != 1 ) {
            	fprintf(p3, "%.20lf,%.20lf,%ld,0,0\n", *currenttime, *best, *evaluation_local);
                fflush(p3);   /* every row on disk as it is written (convergence_csv) */
            }
            if ( exp1[0].test.VTR >= *best ) exp1[0].test.output_stop = 1;
            output->oldbest = *best;
        }
        
        p3 = NULL;    /* kept open (convergence_csv) */
    }
    
    

}

/**
 * @brief print results in gant files. This files are used to generate the
 * Gant char.
 * @param exp1_ void pointer for the main struct experiment_total.
 * @param currenttime  time spent from the beginning.
 * @param code inner code to represent the kind of operation: (1) global search,
 * (2) local search, (3) communication.
 */
void printgant_(void *exp1_, double *currenttime, int *code) {

   
    experiment_total *exp1;
    FILE *p3;
        
        
    exp1 = (experiment_total *) exp1_;
    
    if (exp1[0].test.output == 1) {
        p3 = fopen((char *) exp1[0].test.output_gant_log, "a");
        if (p3 == NULL) {
            fprintf(stderr, "[WARN] printgant_: cannot open %s, skipping\n",
                    exp1[0].test.output_gant_log ? (char*)exp1[0].test.output_gant_log : "NULL");
            fflush(stderr);
            return;
        }
   
        /* %d, not %ld: `code` is an int*. A 32-bit argument read back
           through a 64-bit conversion is undefined -- it survives here
           only because the caller happens to leave the upper half of
           the register clear. The text printed is the same. */
        fprintf(p3, "%.20lf,%d\n", *currenttime, *code);
        
        fclose(p3);
        p3 = NULL;
    }
    
    


}

/**
 * @brief print results in percentage files. This files are used to generate 
 * the percentages char.
 * @param exp1_ void pointer for the main struct experiment_total.
 * @param currenttime  time spent from the beginning.
 * @param value value of the solution sent.
 * @param percentage percentage of improvement.
 */
void printpercentage_(void *exp1_, double *currenttime, double *value, double *percentage) {

   
    experiment_total *exp1;
    FILE *p3;
        
        
    exp1 = (experiment_total *) exp1_;
    
    if (exp1[0].test.output == 1) {

        p3 = hpcopt_open_path((const char *) exp1[0].test.log_percentage);
        if (p3 == NULL) return;
        fprintf(p3, "%.20lf,%lf,%lf\n", *currenttime, *value, *percentage);
        
        fclose(p3);
        p3 = NULL;
    }
    
    


}


/**
 * @brief print results in percentage files. This files are used to generate 
 * the percentages char.
 * @param exp1_ void pointer for the main struct experiment_total.
 * @param best  best solution up to now.
 * @param evaluation_local function evaluations spent by the processor up to 
 * now.
 * @param currenttime  time spent from the beginning.
 * @param locals number of local solver calls spent from the beginning.
 * @param migration number of migration performed up to now.
 */
void printiterationcess_(void *exp1_, double *best, long *evaluation_local, double *currenttime,
        int *locals, int *migration) {

    /* Feed the HDF5 curve from here rather than from each method: only four of
       the ten ever called savehdf5point, so the other six produced an empty
       /convergence and no /best. No solution vector is available at this point;
       the methods that track one pass it separately, and savehdf5point keeps
       the two halves apart. Deliberately outside the test.output guard: with
       HPCOPT_HDF5=1 the curve is wanted even when no CSV is. */
    {
        experiment_total *he = (experiment_total *) exp1_;
        int hdim = he[0].test.bench.dim;
        savehdf5point_(exp1_, best, NULL, &hdim, evaluation_local, currenttime);
    }

   
    experiment_total *exp1;
    output_struct *output;
    FILE *p3;
        
        
    exp1 = (experiment_total *) exp1_;
    output = exp1->output;
    
    if (exp1[0].test.output == 1) {

        p3 = convergence_csv((char *) exp1[0].test.output_graph);   /* kept open */
        if (p3 == NULL) return;

        /* The same output_stop latch as printiteration_, and the same note
           applies: it is not dead, it drops the rows AFTER the one that met
           the VTR, and savehdf5point_ above keeps appending where this stops.
           See printiteration_ for the measurement and for why the CSV is left
           as it is. */
        if ((*best < output->oldbest ) && ((*locals == 0) && (*migration == 0))) {
       
            if ( exp1[0].test.output_stop != 1 ) {
            fprintf(p3, "%.20lf,%.20lf,%ld,0,0\n", *currenttime, *best, *evaluation_local);
            fflush(p3);   /* every row on disk as it is written (convergence_csv) */
            }
            if ( exp1[0].test.VTR >= *best ) exp1[0].test.output_stop = 1;
            output->oldbest = *best;
        } 
        else if ((*locals > 0) || (*migration > 0)) {
            if ( exp1[0].test.output_stop != 1 ) {
            fprintf(p3, "%.20lf,%.20lf,%ld,%d,%d\n", *currenttime, *best, *evaluation_local, *locals, *migration);
            fflush(p3);
            }
            if ( exp1[0].test.VTR >= *best ) exp1[0].test.output_stop = 1;
        }
        
        p3 = NULL;    /* kept open (convergence_csv) */
    }


}




void printverboselocaloutput_(void *exp1_, int *D, double *U, double *fval,int *idp) {
    experiment_total *exp1;
    output_struct *output;
    
    exp1 = (experiment_total *) exp1_;
    output = exp1->output;
    
    if (exp1->test.verbose != 0) {
#ifdef MPI2
            (*output).st1 = MPI_Wtime();
#else
            (*output).st1 = clock();            
#endif

    }
}

void printverboselocaloutput2_(void *exp1_, double *fval, int *idp) {
    double time_local_solver;
    experiment_total *exp1;
    output_struct *output;
    
    exp1 = (experiment_total *) exp1_;
    output = exp1->output;
    
    time_local_solver = 0.0;
    
    if (exp1->test.verbose != 0) {
#ifdef MPI2
            (*output).st2 = MPI_Wtime();
            time_local_solver = (double) ((*output).st2 - (*output).st1);
#else
            (*output).st2 = clock();
            time_local_solver = ((double) ((*output).st2 - (*output).st1) / (double) CLOCKS_PER_SEC);        
#endif

        (*output).st3 = (*output).st3 + time_local_solver;


    }
}

void improvelocalsolver_(void *exp1_, double *fval, double *fvalold ) {
    local_solver *local_s;
    experiment_total *exp1;
    
    exp1 = (experiment_total *) exp1_;   
    local_s = exp1->ls;

    /* Solver-level AUDIT: records every local-search entry/exit so we can answer
     * "do the points fed to the solver actually improve?" per problem class and
     * per local solver. Enabled with LS_AUDIT=<prefix> (the MPI rank is
     * appended); a no-op by default. */
    {
        const char *audit = getenv("LS_AUDIT");
        if (audit && *audit) {
            char fn[1024];
            snprintf(fn, sizeof(fn), "%s.rank%d.csv", audit, exp1->execution.idp);
            FILE *fa = fopen(fn, "a");
            if (fa) {
                double fi = *fvalold, fo = *fval;
                /* Relative to |f_in|, and to |f_out| when f_in is exactly 0:
                   a VEP cost (||R||) is 0 at the parameters that made the
                   data, and a search that starts there and moves away, or a
                   cost that crosses 0, was written as rel 0 whatever f_out
                   was. The sign stays the improvement's: (fi - fo) > 0 is
                   better, for a negative cost too. */
                double den = (fi != 0.0) ? fabs(fi) : fabs(fo);
                double rel = (den != 0.0) ? (fi - fo) / den : 0.0;
                const char *bname = exp1->test.bench.type ? exp1->test.bench.type : "?";
                const char *sname = "?";
                if (exp1->methodScatterSearch && exp1->methodScatterSearch->loptions
                    && exp1->methodScatterSearch->loptions->solver)
                    sname = exp1->methodScatterSearch->loptions->solver;
                /* `ran` = 0 for a search the budget guard stopped on its
                 * very first question: past maxtime - LS_T_SAFETY the eSS keeps
                 * launching local searches and each one hands the point
                 * straight back, but this routine records every one of them as
                 * a local search. Those rows have f_in == f_out and belong in
                 * neither the numerator nor the denominator of an improved%,
                 * and they were in the denominator: 45 % of the rows in task
                 * 2.13's cmaes campaign, 29 % in task 2.8's, and the share
                 * depends on <maxtime>, so no improved% in the phase-2 tables
                 * is comparable between solvers. A collector can now separate
                 * them (validation/collect_phase2_smoke.py).
                 *
                 * It is 1 for any search that took a step, including one the
                 * guard cut later. The nlopt solvers used to be the hole in
                 * that rule: they bound themselves with nlopt_set_maxtime and
                 * never asked the guard, so a search callnlopt_ had already
                 * refused still arrived here as ran=1 and the column
                 * under-counted. Since task 3.0 the skip branch of callnlopt_
                 * calls ls_budget_mark_search_skipped(), so those rows read
                 * ran=0 like every other refused search: on the v3.0.0 LBFGS
                 * A/B, 0 of 263 rows before against 69 of 70 after. */
                if (ftell(fa) == 0)
                    fprintf(fa, "bench,current_bench,solver,f_in,f_out,improved,rel_improv,ran\n");
                fprintf(fa, "%s,%d,%s,%.17g,%.17g,%d,%.6e,%d\n",
                        bname, exp1->test.bench.current_bench, sname,
                        fi, fo, (fo < fi) ? 1 : 0, rel,
                        ls_budget_search_ran());
                fclose(fa);
            }
        }
    }

    
        if ( *fval < *fvalold) {
            (*local_s).state_ls = 1;
            (*local_s).total_local =(*local_s).total_local  +1;
            (*local_s).sucess_local=(*local_s).sucess_local +1;
            (*local_s).num_ls++;
            (*local_s).sucess_interval++;

        } else {
            (*local_s).state_ls = 2;
            (*local_s).num_ls++;
            (*local_s).total_local++;
        }
}

void print_verbose_local_success(experiment_total exp1, int success) {
    if (exp1.test.verbose != 0) {
        if (success == 1) {
            printf(" Exito.\n");
        } else {
            printf(" falla\n");
        }
    }
}

void print_end_file_(experiment_total *exp1, double *U, double *best, result_solver *result) {
    int i, D, idp;
    output_struct *output;
    local_solver *local_s;
    
    D = exp1->test.bench.dim;
    idp = exp1->execution.idp;
    output = exp1->output;
    local_s = exp1->ls;

    if (exp1[0].test.verbose == 1) {
        //if (idp == 0)
        //    printf("Local solver calls %.5lf (successes: %.5lf) time spent --> %.20lf\n",
        //        local_s->total_local, local_s->sucess_local, (*output).st3);
        if (idp == 0) printf("\nBEST SOLUTION:\n");

        for (i = 0; i < D; i++) {
            if (idp == 0) printf("\t%.30lf\n", U[i]);
        }
        if (idp == 0) printf("f(x)=%.30lf\n", *best);


    }
}


void verboseiteration_(void *exp1_, int k,  double starttime, double ftarget, double best, long evaluation_local, int idp) {
    double mediumTime;
    experiment_total *exp1;
    
    exp1 = (experiment_total *) exp1_;
    
    if (exp1->test.verbose != 0) {
#ifdef MPI2
        mediumTime = (double) MPI_Wtime();
        printf("%d-iteration %d best-cost %.10lf evals %.1ld -- TIME %.10lf s -- ftarget %.20lf\n\n", idp, k, best, evaluation_local,
                (double) (mediumTime - starttime), ftarget);  
#else 
        mediumTime = clock();
        
        printf("%d-iteration %d best-cost %.10lf evals %.1ld -- TIME %.10lf s -- ftarget %.20lf\n\n", idp, k, best, evaluation_local,
                ((double) (mediumTime - starttime) / (double) CLOCKS_PER_SEC), ftarget);        
#endif


    }
}

void verboseiterationfortran_(void *exp1_, int *k, double *time,  double *ftarget, double *best, long *evaluation_local, int *par, int *idp) {
    experiment_total *exp1;

    exp1 = (experiment_total *) exp1_;
    
    if (exp1->test.verbose != 0) {
#ifdef MPI2
        printf("%d-iteration %d best-cost %.20lf evals %ld -- TIME %lf s -- ftarget %.20lf\n\n", *idp, *k, *best, *evaluation_local,
                *time, *ftarget);  
#else 
        printf("%d-iteration %d best-cost %.20lf evals %ld -- TIME %lf s -- ftarget %.20lf\n\n", *idp, *k, *best, *evaluation_local,
                *time, *ftarget);        
#endif


    }
}

char * concat_char(int *BUFFER, char *string_eval_total, char * string_eval) {
    char *string_eval_total_aux;
    int len1, len2;
    
    
    len1 = (int) strlen(string_eval_total);
    len2 = (int) strlen(string_eval);

    if (*BUFFER <  (len1 + len2 + 1)) {
        *BUFFER = len1*2 + len2 + 1;
        string_eval_total_aux = (char *) calloc((len1*2 + len2 + 1), sizeof(char));
        memmove( string_eval_total_aux , string_eval_total , len1);
        memmove( string_eval_total_aux+len1 , string_eval , len2);                        
                                
        string_eval_total = string_eval_total_aux;
    } else {
        string_eval_total_aux = strcat(string_eval_total,(const char *) string_eval);
        string_eval_total = string_eval_total_aux;
    }
    
    return string_eval_total;
    
}


char* delete_substring(char* str, const char* substr) {
    size_t len_str = strlen(str);
    size_t len_substr = strlen(substr);
    char* p = str;
    while ((p = strstr(p, substr)) != NULL) {
       memmove(p, p + len_substr, len_str - (p - str) - len_substr + 1);
       len_str -= len_substr;
   }
   return str;
}


/**
 * @brief this function generates a convergence MATLAB graph with the files of 
 * all slaves.
 * @param exp1_ void pointer for the main struct experiment_total.
 * @param string path of the convergence output graph of the master.
 * @param string2 path of the convergence output graph of the spacific slave.
 * @param color char variable for color lines.
 * @param ancho_linea char variable for line width.
 * @param marca char variable for the mark graph.
 * @param par binary parametter: 1 if the program is parallel, 0 in the 
 * opposite case.
 * @param idp  identification number of the processors.
 * @param NPROC total number of processors.
 * @param func binary parametter: 1 if it is the fisrt time to enter in this 
 * function, 0 in the opposite case.
 * @param end binary parametter: 1 if the specific slave is the last, 0 in the 
 * opposite case.
 * @param initp binary parametter: 1 indicates the id, where the program are 
 * going to begin to print the stairs matlab function; 0 in the opposite case.
 */
void matlab_plot_file(experiment_total exp1,  char *string,  char *string2, const char *color, int ancho_linea,  
        const char *marca, int par, int idp, int NPROC, int func, int end, int initp ) {

        char *path;
        int len,salir,init, contador_puntos;
        const char *mfile;
        const char *auxchar;
        double eval, fx;
        int iter, ls, mi;
        char *string_eval_total, *string_fx_total, *string_evalr_total, *string_ls_total, *string_mi_total;
        char *string_eval, *string_fx, *string_evalr, *string_mi, *string_ls;
        struct line_reader lr;
        /*int BIG_BUFFER = 10000;*/
        FILE *p3, *p4;
        int BUFFER1;
        int BUFFER2;
        int BUFFER3,BUFFER4,BUFFER5;
        int SIZE_PATH;
        int i,j;
        char *line;
        int contadorXXX;
        char *numberid;

        line = NULL;
        BUFFER1=1000;
        BUFFER2=1000;
        BUFFER3=1000;
        BUFFER4=1000;
        BUFFER5=1000;        
        SIZE_PATH = 5000;
        
        p3 = fopen(string2, "r");
        if (p3 == NULL) return;
        {
            struct stat st_p3_;
            /* string2 is an MPI-gathered per-process path; for some coshade ranks it
               resolves to a directory. fopen(dir) succeeds but reading yields EISDIR,
               which used to abort the master via perror/exit(1). Skip non-regular files
               just like a missing file above. */
            if (fstat(fileno(p3), &st_p3_) != 0 || !S_ISREG(st_p3_.st_mode)) {
                fclose(p3);
                return;
            }
        }
       
        
        mfile = ".m";
        path = (char *) malloc(SIZE_PATH*sizeof(char));
	numberid = (char *) malloc(100*sizeof(char));
	sprintf(numberid,"%d",idp);
        //strcpy(path,string,strlen(string)-4-3-strlen(numberid));
        strcpy(path, string);
        const char* substr = ".csv";
	delete_substring(path, substr);
        strcat(path, mfile);
        p4 = fopen(path, "a");  
        if (p4 == NULL) {
            /* exit(0) here tore down the WHOLE MPI run -- and with status 0, so
             * SLURM reported success -- because one auxiliary .m file could not
             * be opened, after the optimization had already finished and before
             * the HDF5 merge. A plot file that cannot be written is not a reason
             * to lose the results. */
            fprintf(stderr, "WARNING: cannot open %s for the MATLAB plot file; "
                    "skipping it.\n", path != NULL ? path : "(null)");
            fclose(p3);
            free(path);
            return;
        }
        
        string_fx_total = ( char *) malloc((BUFFER2+1)*sizeof(char));
        string_fx   = (char *) malloc((BUFFER2+1)*sizeof(char));     
        
        string_eval = (char *) malloc((BUFFER1+1)*sizeof(char));
        string_eval_total = ( char *) malloc((BUFFER1+1)*sizeof(char));

        string_evalr = (char *) malloc((BUFFER3+1)*sizeof(char));
        string_evalr_total = ( char *) malloc((BUFFER3+1)*sizeof(char));
        
        string_mi = (char *) malloc((BUFFER3+1)*sizeof(char));
        string_mi_total = ( char *) malloc((BUFFER3+1)*sizeof(char));
        
        string_ls = (char *) malloc((BUFFER3+1)*sizeof(char));
        string_ls_total = ( char *) malloc((BUFFER3+1)*sizeof(char));        
        
        sprintf(string_eval_total, " ");
        sprintf(string_fx_total, " ");
        sprintf(string_evalr_total, " ");        
        sprintf(string_eval, " ");
        sprintf(string_fx, " ");  
        sprintf(string_evalr, " "); 
        sprintf(string_ls_total, " ");        
        sprintf(string_ls, " ");
        sprintf(string_mi_total, " ");        
        sprintf(string_mi, " ");
        
        salir = 0;
        lr_init(&lr, p3);

    if (func == 1) {
        fprintf(p4, "function [ timeline linebest ] = convergence()\n");
        if (par == 1) {
            fprintf(p4, "function new_p = prev_interpol(x1,p1,xx);\n");
            fprintf(p4, "    new_p = ones(length(xx), 1 );\n");
            fprintf(p4, "    for i=1:length(xx)\n");
            fprintf(p4, "        ind = find(x1==xx(i));\n");
            fprintf(p4, "        if (isempty(ind)) \n");
            fprintf(p4, "            ind = max(find(x1<xx(i)));\n");
            fprintf(p4, "            if (isempty(ind) )\n");
            fprintf(p4, "                new_p(i) = unique(p1(1));\n");
            fprintf(p4, "            else\n");
            fprintf(p4, "                new_p(i) = unique(p1(ind));\n");
            fprintf(p4, "            end\n");
            fprintf(p4, "        else\n");
            fprintf(p4, "            new_p(i) = unique(p1(ind));\n");
            fprintf(p4, "        end\n");
            fprintf(p4, "    end\n");
            fprintf(p4, "    return\n");
            fprintf(p4, "end\n");
        }
    }

     contador_puntos = 0;
    eval = -1;
    fx = -1;
    init = 0;
    while (salir == 0) {
            
            line = next_line(&lr, &len);
            
            if (line != NULL ) {
                    auxchar = "%lf,%lf,%d,%d,%d";
                    sscanf(line, auxchar, &eval, &fx, &iter, &ls, &mi);
            } else {
                salir = 1;
            }
                if ((eval == -1 && fx == -1) || (salir == 1)) {
                    if (init == 1) {
                        sprintf(string_eval, " ];");
                        sprintf(string_fx, " ];");
                        sprintf(string_evalr, " ];");
                        sprintf(string_ls, " ];");
                        sprintf(string_mi, " ];");
                        
                        string_eval_total = concat_char(&BUFFER1, string_eval_total, string_eval);
                        string_ls_total = concat_char(&BUFFER1, string_ls_total, string_ls);
                        string_mi_total = concat_char(&BUFFER1, string_mi_total, string_mi);
                        string_fx_total = concat_char(&BUFFER2, string_fx_total, string_fx);
                        string_evalr_total = concat_char(&BUFFER3, string_evalr_total, string_evalr);
                        
                        fprintf(p4, "%s\n", string_eval_total);
                        fprintf(p4, "%s\n", string_mi_total);
                        fprintf(p4, "%s\n", string_ls_total);
                        fprintf(p4, "%s\n", string_fx_total);
                        fprintf(p4, "%s\n", string_evalr_total);
                        sprintf(string_eval, " ");
                        sprintf(string_fx, " ");
                        sprintf(string_evalr, " ");
                        contador_puntos++;
                    }
                    init = 1;
                    sprintf(string_eval_total, " ");
                    sprintf(string_mi_total, " ");
                    sprintf(string_ls_total, " ");
                    sprintf(string_fx_total, " ");
                    sprintf(string_eval, " ");
                    sprintf(string_mi, " ");
                    sprintf(string_ls, " ");                    
                    sprintf(string_fx, " ");   
                    sprintf(string_evalr_total, " ");
                    sprintf(string_evalr, " ");                      
                    if (par == 0) {
                        sprintf(string_fx_total, "p%d = [ ", contador_puntos+1);
                        sprintf(string_eval_total, "x%d = [ ", contador_puntos+1);
                        sprintf(string_mi_total, "mi%d = [ ", contador_puntos+1);
                        sprintf(string_ls_total, "ls%d = [ ", contador_puntos+1);
                        sprintf(string_evalr_total, "i%d = [ ", contador_puntos+1);
                    } else {
                        sprintf(string_fx_total, "p%d_%d = [ ", contador_puntos+1, idp+1);
                        sprintf(string_eval_total, "x%d_%d = [ ", contador_puntos+1, idp+1);
                        sprintf(string_mi_total, "mi%d_%d = [ ", contador_puntos+1, idp+1); 
                        sprintf(string_ls_total, "ls%d_%d = [ ", contador_puntos+1, idp+1); 
                        sprintf(string_evalr_total, "i%d_%d = [ ", contador_puntos+1,idp+1);                        
                    }
                } else {
                    sprintf(string_fx, " %.20lf ", fx);
                    sprintf(string_evalr, " %d ", iter);
                    if (ls == -1) sprintf(string_ls, " 0 "); else sprintf(string_ls, " %d ", ls);
                    if (ls == -1) sprintf(string_mi, " 0 "); else sprintf(string_mi, " %d ", mi);
                    sprintf(string_eval, " %.20lf ", eval);
                    string_eval_total = concat_char(&BUFFER1, string_eval_total, string_eval);
                    string_ls_total = concat_char(&BUFFER5, string_ls_total, string_ls);
                    string_mi_total = concat_char(&BUFFER4, string_mi_total, string_mi);
                    string_fx_total = concat_char(&BUFFER2, string_fx_total, string_fx);
                    string_evalr_total = concat_char(&BUFFER3, string_evalr_total, string_evalr);
                    eval = -1; fx = -1; iter=-1; ls = -1; mi=-1;
                }
        }
        
        
        /* A warning, not the end of the world. next_line returns NULL both at
           end of file and on error, so a transient read failure here used to
           take the whole MPI job down -- after the optimisation had finished
           and before h5out_merge ran, which threw the results away with it.
           The loop above already copes with a short read by writing what it
           has. */
        if (!feof(p3)) {
                fprintf(stderr, "WARNING: stopped reading %s early; the plot it "
                        "feeds may be incomplete.\n", path);
        }
        
	lr_free(&lr);
        
        if (end == 1) {
#if MPI2        
            j=0;
            fprintf(p4, "vector_TIME_RUN%d = [", j+1);
            for (i = initp; i < NPROC+1; i++) {
                fprintf(p4, " x%d_%d(length(x%d_%d)) ", j + 1,i, j + 1,i);
            }
            fprintf(p4, "];\n");
            fprintf(p4, "vector_EVAL_RUN1 = [", j+1);
            for (i = initp; i < NPROC+1; i++) {
                fprintf(p4, " p%d_%d(length(p%d_%d)) ", j + 1,i, j + 1,i);
            }
            fprintf(p4, "];\n");
            fprintf(p4, "VTR=%.20lf;\n", exp1.test.VTR);
            fprintf(p4, "filter_FX = find(vector_EVAL_RUN%d<=VTR);\n", j+1);
            fprintf(p4, "if (isempty(filter_FX))\n");
            fprintf(p4, "[MIN_R, ii_R] = min (vector_TIME_RUN%d);\n", j+1);
            fprintf(p4, "else\n");
            fprintf(p4, "[MIN_R, ii_R] = min (vector_TIME_RUN%d(filter_FX));\n", j+1);
            fprintf(p4, "end\n");
            fprintf(p4, "index = find(vector_TIME_RUN%d == MIN_R);\n", j+1);
            fprintf(p4, "MIN_RUN1 = vector_TIME_RUN%d(index(1));\n", j+1);
            fprintf(p4, "xx1_RUN%d = [",j+1);
            for (i = initp; i < NPROC+1; i++) {
                fprintf(p4, " x%d_%d ", j+1,i);
            }
            fprintf(p4, "];\n");
            fprintf(p4, "xx2_RUN%d = unique(sort(xx1_RUN%d));\n",j+1,j+1);
            fprintf(p4, "indice_RUN%d = find(xx2_RUN%d==MIN_RUN%d);\n",j+1,j+1,j+1);
            fprintf(p4, "xx_RUN%d= xx2_RUN%d(1:indice_RUN%d);\n",j+1,j+1,j+1);
            fprintf(p4, "pp_RUN%d = ones(%d,length(xx_RUN%d));\n", j+1,NPROC,j+1);
            contadorXXX=1;
            for (i = initp; i < NPROC+1; i++) {
                fprintf(p4, " pp_RUN%d(%d,:) = prev_interpol(x%d_%d,p%d_%d,xx_RUN%d);\n", j+1,contadorXXX, j+1,i,j+1,i,j+1);
                contadorXXX++;
            }
            fprintf(p4, "if (size(pp_RUN1) > 1 )\n");
            fprintf(p4, "\t[ linpp_RUN%d, ind_RUN%d ] = min(pp_RUN%d);\n",j+1,j+1,j+1);
            fprintf(p4, "else\n");
            fprintf(p4, "\tlinpp_RUN1 = pp_RUN1;\n");
            fprintf(p4, "end;\n");
            
        fprintf(p4, "timeline = xx_RUN1;\n");
        fprintf(p4, "linebest = linpp_RUN1;\n");
        fprintf(p4, "stairs(timeline,linebest,'-r','LineWidth',2,'Markersize',4); hold on;\n");
        for (i = initp; i < NPROC+1; i++) {
            fprintf(p4, "stairs(x%d_%d,p%d_%d,'-k','LineWidth',2,'Markersize',4); hold on;\n",j+1,i,j+1,i);
        }
        fprintf(p4, "stairs(timeline,linebest,'-r','LineWidth',2,'Markersize',4); hold on;\n");
                   
        /* LOG AXES ONLY FOR VALUES A LOG AXIS CAN SHOW, decided by the .m from
           what it plots. This was `exp1.test.VTR > 0`, which says nothing about
           the data: the campaigns' <vtr> of -1e100 gave a linear axis over
           costs spanning decades, and a positive <vtr> over a cost that goes
           negative (a log-likelihood with estimated noise, PEtab_PL_v4_0_0) a
           log axis MATLAB cannot draw those values on. Every curve the stairs
           calls above draw is in plotted_fx (the costs, the Y axis) and in
           plotted_t (their times, the X axis), and EACH AXIS IS DECIDED BY ITS
           OWN VALUES: the costs say nothing about the times, and a time of 0 --
           a curve's first row -- is a point a log X axis cannot show. */
        fprintf(p4, "plotted_fx = [ linebest(:)");
        for (i = initp; i < NPROC+1; i++) {
            fprintf(p4, "; p%d_%d(:)", j+1, i);
        }
        fprintf(p4, " ];\n");
        fprintf(p4, "plotted_t = [ timeline(:)");
        for (i = initp; i < NPROC+1; i++) {
            fprintf(p4, "; x%d_%d(:)", j+1, i);
        }
        fprintf(p4, " ];\n");
        fprintf(p4,"set(gca,'FontSize',12,'TickDir','out','Box','On','LineWidth',2.0);\n");
        fprintf(p4, "if (all(plotted_fx > 0))\n");
        fprintf(p4, "set(gca, 'YScale', 'log');\n");
        fprintf(p4, "end\n");
        fprintf(p4, "if (all(plotted_t > 0))\n");
        fprintf(p4, "set(gca, 'XScale', 'log');\n");
        fprintf(p4, "end\n");
        fprintf(p4,"title('Convergence curves');\n");
        fprintf(p4,"xlabel('Wall-time (s)','FontSize',12);  ylabel('f(x)','FontSize',12);\n");
        fprintf(p4,"hleg1 = legend('minimum value in all runs', 'slave runs');\n");
        fprintf(p4,"\nend");  
#else    
        fprintf(p4, "timeline1 = x1;\n");
        fprintf(p4, "linebest1 = p1;\n");
        fprintf(p4,"\n\nend");        
#endif
        } 

        
        free(string_eval);
        free(string_fx);
        free(string_fx_total);
        free(string_eval_total);
        free(string_evalr);
        free(string_evalr_total);     
        free(path);
	free(numberid);
        string_eval = NULL;
        string_fx = NULL;
        string_fx_total = NULL;
        string_evalr = NULL;
        string_evalr_total = NULL;        
        string_eval_total = NULL;
        path = NULL;
        fclose(p3);
        fclose(p4);
        p3 = NULL;
        p4 = NULL;
	numberid = NULL;
}

/**
 * @brief this function generates a gantt char with the gantt files of all slaves.
 * @param exp1 main struct experiment_total.
 * @param init1 binary parametter: 1 if it is the fisrt time to enter in this 
 * function, 0 in the opposite case.
 * @param end binary parametter: 1 if the specific slave is the last, 0 in the 
 * opposite case.
 * @param stringpath path to print the matlab code.
 * @param maxsize  number of rows of the gantt file.
 */
void matlab_plot_file_gant(experiment_total exp1,  int init1, int end, char* stringpath, int maxsize) {

        char *path;
        const char *mfile;
        const char *auxchar;
        double time,OLDtime;
        int len, state, currentstate, contador;
        struct line_reader lr;
        /*int BIG_BUFFER = 10000;*/
        FILE *p3, *p4;
        int salir,i;
        char *line;
        line = NULL;
        int init;
     
        
        p3 = (stringpath != NULL) ? fopen(stringpath, "r") : NULL;
        if (p3 == NULL) return;
        mfile = ".m";
        path = (char *) calloc(1000,sizeof(char));
        if (path == NULL) { fclose(p3); return; }
        copy_without_suffix(path, 1000, (const char *) exp1.test.output_gant_log, 8);
        strcat( path, mfile);
        p4 = fopen(path, "a");
        if (p4 == NULL) {
            /* exit(0) here tore down the WHOLE MPI run -- and with status 0, so
             * SLURM reported success -- because one auxiliary .m file could not
             * be opened, after the optimization had already finished and before
             * the HDF5 merge. A plot file that cannot be written is not a reason
             * to lose the results. */
            fprintf(stderr, "WARNING: cannot open %s for the MATLAB plot file; "
                    "skipping it.\n", path != NULL ? path : "(null)");
            fclose(p3);
            free(path);
            return;
        }
        
        lr_init(&lr, p3);


        salir = 0;
        init = 0;
        contador = 0;
        time = -1;
        state = -1;

 
        while (salir == 0) {
            
            line = next_line(&lr, &len);
            
            if (line != NULL ) {
                    auxchar = "%lf,%d";
                    sscanf(line, auxchar, &time, &state);
            } else {
                salir = 1;
            }
                
            if ((time != -1 && state != -1)) {
                if (init == 0) {
                    if (init1 == 1) {
                        fprintf(p4,"clear all;\n");
                        fprintf(p4,"close all;\n\n");
                        fprintf(p4,"data = [ %lf ", time);
                        contador++;                        
                    }
                    else {
                        fprintf(p4,"\n   %lf ", time);
                        contador++;
                    }
                    OLDtime= time;
                    currentstate=1;
                    init=1;
                } else { 
                
                if (currentstate==1) {
                    if (state == 1) {
                        fprintf(p4," %lf ", time);
                        OLDtime= time;
                        currentstate=1;
                        contador++;                        
                    }
                    if (state == 2) {
                        fprintf(p4," %lf ", time);
                        OLDtime= time;
                        currentstate=2;
                        contador++;                        
                    }                    
                    if (state == 3) {
                        fprintf(p4," %lf ", OLDtime);
                        contador++;  
                        fprintf(p4," %lf ", time);                        
                        OLDtime= time;
                        currentstate=3;
                        contador++;                        
                    }                     
                }
                
                if (currentstate==2) {
                    if (state == 1) {
                        fprintf(p4," %lf ", OLDtime);
                        contador++;  
                        fprintf(p4," %lf ", time);
                        OLDtime= time;
                        currentstate=1;
                        contador++;                        
                    }
                }  
                
                if (currentstate==3) {
                    if (state == 1) {
                        fprintf(p4," %lf ", time);
                        OLDtime= time;
                        currentstate=1;
                        contador++;                        
                    }
                }                 
                }
            }
        }
        
        if ( (contador -  (maxsize)) < 0 ) {
            contador = (maxsize)-contador;
            for (i=0;i<contador;i++) {
                fprintf(p4, " 0 ");
            }
        }
        
        if (end == 1) {
            fprintf(p4, "];\n");
            fprintf(p4, "slots = data(:,1:end);\n");
            fprintf(p4, "linex= [];\n");
            fprintf(p4, "liney= [];\n");
            
            fprintf(p4, "for i = length(slots(1,:)):-1:2\n");
            fprintf(p4, "    line=[ ];\n");
            fprintf(p4, "    for j = 1:1:length(slots(:,1))\n");
            fprintf(p4, "        if slots(j,i) > 0 \n");
            fprintf(p4, "           valueprev = slots(j,i);\n");
            fprintf(p4, "           slots(j,i) = slots(j,i)-slots(j,i-1); \n");
            fprintf(p4, "           if slots(j,i) > 0\n");            
            fprintf(p4, "                if mod(i,3) == 1 \n");
            fprintf(p4, "                    if i ~= 2\n");
            fprintf(p4, "                        linex = [linex; valueprev];\n");            
            fprintf(p4, "                        liney = [liney; j];\n");   
            fprintf(p4, "                    end\n");   
            fprintf(p4, "                end\n");   
            fprintf(p4, "           end\n");   
            fprintf(p4, "        end\n");   
            fprintf(p4, "    end\n");               
            fprintf(p4, "end\n\n");

            fprintf(p4, "linex=linex'\n");
            fprintf(p4, "liney=liney'\n");
            
            fprintf(p4, "figure\n");            
            fprintf(p4, "h = barh(slots,'stacked');\n");
            fprintf(p4, "title('Visual Logs');\n");
            fprintf(p4, "xlabel('Time','FontSize',25);\n");
            fprintf(p4, "ylabel('Processes','FontSize',25);\n");
            fprintf(p4, "set(gca, 'YDir', 'reverse','FontSize',25);\n");
            fprintf(p4, "set(h(1), 'facecolor', 'blue', 'EdgeColor', 'blue');\n");
            fprintf(p4, "for i = 2:3:(length(slots(1,:))-2)\n");
            fprintf(p4, "   set(h(i), 'facecolor', 'cyan', 'EdgeColor', 'cyan');\n");
            fprintf(p4, "   set(h(i+1), 'facecolor', 'green', 'EdgeColor', 'green');\n");
            fprintf(p4, "   set(h(i+2), 'facecolor', 'red', 'EdgeColor', 'red');\n");
            fprintf(p4, "end\n");
            fprintf(p4, "legend(h,'init stage','global search','local search', 'communications');\n");
            fprintf(p4, "hold on;\n");
            fprintf(p4, "plot(linex,liney,'rs','MarkerSize',10,'MarkerFaceColor','r','MarkerEdgeColor', [0.5 0 0]);\n");
            fprintf(p4, "set(gcf,'PaperPosition',[0 0 80 60]);\n");

                        
        } else {
            fprintf(p4, ";\n");
        }
     
        free(path);
        path = NULL;
        fclose(p3);
        fclose(p4);
        p3 = NULL;
        p4 = NULL;


}

/**
 * @brief this function generates a percentage char with the percentege output
 *  files of all slaves.
 * @param exp1 main struct experiment_total.
 * @param end binary parametter: 1 if the specific slave is the last, 0 in the 
 * opposite case.
 * @param stringpath path to print the matlab code.
 * @param idppar  identification number of the processor.
 */
void matlab_plot_file_porcentage(experiment_total exp1, int end, char* stringpath, int idppar) {
        int i;
        char *path;
        int init1;
        const char *mfile;
        const char *auxchar;
        double time,fx,porcentage;
        int len, contador;
        struct line_reader lr;
        /*int BIG_BUFFER = 10000;*/
        FILE *p3, *p4;
        char *line;
        line = NULL;

        init1 = 1;
        p3 = (stringpath != NULL) ? fopen(stringpath, "r") : NULL;
        if (p3 == NULL) return;
        mfile = ".m";
        path = (char *) calloc(500,sizeof(char));
        if (path == NULL) { fclose(p3); return; }
        copy_without_suffix(path, 500, (const char *) exp1.test.log_percentage, 4);
        strcat( path, mfile);
        p4 = fopen(path, "a");
        if (p4 == NULL) {
            /* exit(0) here tore down the WHOLE MPI run -- and with status 0, so
             * SLURM reported success -- because one auxiliary .m file could not
             * be opened, after the optimization had already finished and before
             * the HDF5 merge. A plot file that cannot be written is not a reason
             * to lose the results. */
            fprintf(stderr, "WARNING: cannot open %s for the MATLAB plot file; "
                    "skipping it.\n", path != NULL ? path : "(null)");
            fclose(p3);
            free(path);
            return;
        }
        
        lr_init(&lr, p3);


        contador = 0;
        auxchar = "%lf,%lf,%lf";

        /* A ROW IS A LINE sscanf READ THREE NUMBERS FROM, and nothing else
           decides it. The three values used to start at -1.0 and a row was
           written only when none of them was still -1.0, the "not read" mark:
           so a row whose BestFx or Percentage is exactly -1 -- a cost can be
           negative (PEtab_PL_v4_0_0 ends near -8.6e3) and a percentage too --
           was dropped as if it had not been read; and the loop tested the
           values once more after next_line had returned NULL, with the last
           row's numbers still in them, so the last row was always written
           twice. The count sscanf returns is what says whether this line is a
           row (the CSV header is not one). */
        while ((line = next_line(&lr, &len)) != NULL) {
            if (sscanf(line, auxchar, &time, &fx, &porcentage) != 3) continue;
            if (init1 == 1) {
                fprintf(p4,"porcent%d = [ %lf %lf %lf ;", idppar, time, fx, porcentage);
                init1=0;
            }
            else {
                fprintf(p4,"\n %lf  %lf  %lf;", time, fx, porcentage);
            }
            contador++;
        }
        lr_free(&lr);

        /* NO ROW, NO PLOT. A percentage.csv with its header alone (a rank that
           never migrated) wrote " ];" without the "porcent%d = [" that opens
           it, and every line below then read a porcent%d nobody had set: the
           .m stopped with an error there. A comment says why there is nothing. */
        if (contador == 0) {
                fprintf(p4, "%% porcent%d: no row in %s, nothing to plot\n", idppar, stringpath);
        } else {
                fprintf(p4, " ];");

                fprintf(p4, "\n\ntime%d = porcent%d(:,1)';\n", idppar, idppar);
                fprintf(p4, "fx%d = porcent%d(:,2)';\n", idppar, idppar);
                fprintf(p4, "sizeporcent = size(porcent%d(:,2)')';\n", idppar);
                fprintf(p4, "size%d=sizeporcent(2);\n", idppar);
                fprintf(p4, "vector%d=1:size%d;\n", idppar, idppar);
                fprintf(p4, "porc%d = porcent%d(:,3)';\n", idppar, idppar);
                fprintf(p4, "figure;\n");                
                fprintf(p4, "bar(vector%d,porc%d); hold on;\n", 
                        idppar, idppar);
                fprintf(p4, "title('Evolution of the improvement in the procesor %d','FontSize',22);\n", 
                        idppar);
                fprintf(p4, "xlabel('Number of migration','FontSize',22); \n" );
                fprintf(p4, "ylabel('Porcentage of improvement','FontSize',22);\n");
                fprintf(p4, "hold off; \n\n");
        }

     
        free(path);
        path = NULL;
        fclose(p3);
        fclose(p4);
        p3 = NULL;
        p4 = NULL;

}

int row_count(char* stringpath) {

        const char *auxchar;
        double time;
        int len, state, currentstate, contador;
        struct line_reader lr;
        /*int BIG_BUFFER = 10000;*/
        FILE *p3;
        int salir;
        char *line;
        line = NULL;
        int init;
     
        
        p3 = (stringpath != NULL) ? fopen(stringpath, "r") : NULL;
        if (p3 == NULL) return 0;

        
        lr_init(&lr, p3);


        salir = 0;
        init = 0;
        contador = 0;
        time = -1.0;
        state = -1;
        
        while (salir == 0) {
            
            line = next_line(&lr, &len);
            
            if (line != NULL ) {
                    auxchar = "%lf,%d";
                    sscanf(line, auxchar, &time, &state);
            } else {
                salir = 1;
            }
                
            if ((time != -1 && state != -1)) {
                if (init == 0) {
                    contador++;
                    currentstate=1;
                    init=1;
                } else {
                
                  if (currentstate==1) {
                    if (state == 1) {
                        currentstate=1;
                        contador++;                        
                    }
                    if (state == 2) {
                        currentstate=2;
                        contador++;                        
                    }                    
                    if (state == 3) {
                        currentstate=3;
                        contador++;contador++;                          
                    }                     
                  }
                
                  if (currentstate==2) {
                    if (state == 1) {
                        currentstate=1;
                        contador++;contador++;                          
                    }
                  }  
                
                  if (currentstate==3) {
                    if (state == 1) {
                        currentstate=1;
                        contador++;                        
                    }
                  }  
                }
            }
        }
        
     
        fclose(p3);
        p3 = NULL;

        if ((contador-1) % 3 != 0) {
            contador = contador + (3-(contador-1)%3);
        }
        return contador;
}

double varianze(double *array, double avg, int size) {
    int i;
    double suma;
    suma = 0;
    for (i=0;i<size;i++){
        suma = pow(array[i]-avg,2);
    }
    
    suma = suma / (double) (size-1);
    
    return suma;
}

char select_color(int i) {
    if (i == 0) {
        return 'c';
    } else if (i == 1) {
        return 'm';
    } else if (i == 2) {
        return 'y';
    } else if (i == 3) {
        return 'k';
    } else if (i == 4) {
        return 'r';
    } else if (i == 5) {
        return 'g';
    } else if (i == 6) {
        return 'b';
    } else if (i == 7) {
        return 'w';
    } else {
        return 'c';
    }
    
}

char select_marca(int i) {
    int result;

    result = (int) (i / 8);

    if (result == 0) {
        return 'e';
    } else if (result == 1) {
        return 'x';
    } else if (result == 2) {
        return '*';
    } else if (result == 3) {
        return 'o';
    } else if (result == 4) {
        return '.';
    } else if (result == 5) {
        return '+';
    } else if (result == 6) {
        return 's';
    } else if (result == 7) {
        return 'd';
    } else {
        return 'e';
    }
}

/**
 * @brief this function generate a convergence MATLAB graph with the files of 
 * all slaves.
 * 
 */
void plot_file(experiment_total exp1, int par, int idp, int NPROC) {

    char *string,*string2, *string3, *string4, *string5, *string6;
    char *vectstring, *vectstring2, *vectstring3;
    int f,i,end,init,maxsize_aux,maxsize;
    
    if (par == 1) {
#ifdef MPI2
        char color;
        char marca;

        color = select_color(idp % 8);
        marca = select_marca(idp);

        string = (char *) calloc(1024, sizeof(char));
        vectstring = (char *) calloc(1024*NPROC, sizeof(char));
        string2 = (char *) calloc(1024, sizeof(char));
        
        sprintf(string,"%s",exp1.test.output_graph);
        MPI_Gather(string, 1024, MPI_CHAR, vectstring, 1024, MPI_CHAR, 0, MPI_COMM_WORLD);
        
        if (idp == 0 ) {
            for (i=0;i<NPROC;i++) {
                memmove(string2, &vectstring[i*1024], 1024* sizeof(char));
                if (i == 0 ) f=1; else f=0;
                if (i == NPROC-1) end=1; else end=0;
                matlab_plot_file(exp1,string, string2, &color, 2, &marca, 1, i-1, NPROC-1,f,end, 0);
            }
            
        }
        MPI_Barrier(MPI_COMM_WORLD);
        
        free(string);
        free(string2);
        free(vectstring);
    
        //remove(exp1.test.log_percentage);

        
        string3 = (char *) calloc(1024, sizeof(char));
        vectstring2 = (char *) calloc(1024*NPROC, sizeof(char));
        sprintf(string3,"%s",exp1.test.output_gant_log);
        string4 = (char *) calloc(1024, sizeof(char));
        

        MPI_Gather(string3, 1024, MPI_CHAR, vectstring2, 1024, MPI_CHAR, 0, MPI_COMM_WORLD);

        maxsize = 0;
        if (idp == 0 ) {
            
            for (i=0;i<NPROC;i++) {
                memmove(string4, &vectstring2[i*1024], 1024* sizeof(char));
                maxsize_aux = row_count(string4);
                if ( maxsize_aux > maxsize) maxsize = maxsize_aux;
            }

            for (i=0;i<NPROC;i++) {
                memmove(string4, &vectstring2[i*1024], 1024* sizeof(char));
                if (i == 0) init=1; else init=0;
                if (i == (NPROC-1)) end=1; else end=0;
                matlab_plot_file_gant(exp1, init, end, string4,maxsize);
            }        
        }

        
        MPI_Barrier(MPI_COMM_WORLD);
        free(string3);
        free(string4);
        free(vectstring2);        
        
#endif

    } else {
        char color;
        char marca;
        string = (char *) calloc(1024, sizeof(char));

        sprintf(string,"%s",exp1.test.output_graph);

        matlab_plot_file(exp1,exp1.test.output_graph, string,&color,2, &marca, 0, 0, NPROC,1,1,0);
	free(string);
	string=NULL;
    }
    
    
    
}

/**
 * @brief this function manages the generation of the differents graphs.
 * @param exp1 main struct experiment_total.
 * @param par binary parametter: 1 if the program is parallel, 0 in the 
 * opposite case.
 * @param idp identification number of the processors.
 * @param NPROC total number of processors.
 */
void plot_file_cess(experiment_total exp1, int par, int idp, int NPROC) {
    char *string,*string2, *string3, *string4, *string5, *string6;
    char *vectstring, *vectstring2, *vectstring3;
    int maxsize_aux, maxsize; 
    int f,i,end,init;
    
    if (par == 1) {
#ifdef MPI2

        char color;
        char marca;

        color = select_color(idp % 8);
        marca = select_marca(idp);

        string = (char *) calloc(1024, sizeof(char));
        vectstring = (char *) calloc(1024*NPROC, sizeof(char));
        sprintf(string,"%s",exp1.test.output_graph);
        string2 = (char *) calloc(1024, sizeof(char));
        
        MPI_Gather(string, 1024, MPI_CHAR, vectstring, 1024, MPI_CHAR, 1, MPI_COMM_WORLD);
        
            
        if (idp == 1 ) {
            for (i=1;i<NPROC;i++) {
                memmove(string2, &vectstring[i*1024], 1024* sizeof(char));
                if (i == 1 ) f=1; else f=0;
                if (i == NPROC-1) end=1; else end=0;
                matlab_plot_file(exp1,string, string2, &color, 2, &marca, 1, i-1, NPROC-1,f,end, idp);
//                remove(string2);                
            }
        }
        
        MPI_Barrier(MPI_COMM_WORLD);
        free(string);
        free(string2);
        free(vectstring);
        string=NULL; string2=NULL; vectstring=NULL;
        
        string5 = (char *) calloc(1024, sizeof(char));
        vectstring3 = (char *) calloc(1024*NPROC, sizeof(char));
        sprintf(string5,"%s",exp1.test.log_percentage);
        string6 = (char *) calloc(1024, sizeof(char));
        MPI_Gather(string5, 1024, MPI_CHAR, vectstring3, 1024, MPI_CHAR, 0, MPI_COMM_WORLD);
        
        
        if (idp == 0 ) {
		i=0;
                memmove(string6, &vectstring3[i*1024], 1024* sizeof(char));
                end=1;
                matlab_plot_file_porcentage(exp1, end, string6, 0);
//                remove(string6);
        }
        MPI_Barrier(MPI_COMM_WORLD);
        

        free(string5);
        free(string6);
        free(vectstring3);          
        
        string3 = (char *) calloc(1024, sizeof(char));
        vectstring2 = (char *) calloc(1024*NPROC, sizeof(char));
        sprintf(string3,"%s",exp1.test.output_gant_log);
        string4 = (char *) calloc(1024, sizeof(char));
        
        MPI_Gather(string3, 1024, MPI_CHAR, vectstring2, 1024, MPI_CHAR, 0, MPI_COMM_WORLD);
        maxsize = 0;
        
        if (idp == 0 ) {
            for (i=0;i<NPROC;i++) {
                memmove(string4, &vectstring2[i*1024], 1024* sizeof(char));
                maxsize_aux = row_count(string4);
                if ( maxsize_aux > maxsize) maxsize = maxsize_aux;
            }
            
            
            for (i=0;i<NPROC;i++) {
                memmove(string4, &vectstring2[i*1024], 1024* sizeof(char));
                if (i==0) init=1; else init=0;
                if (i == (NPROC-1)) end=1; else end=0;
                matlab_plot_file_gant(exp1, init, end, string4, maxsize); 
 //               remove(string4);
            }        
        }

        
        MPI_Barrier(MPI_COMM_WORLD);
        free(string3);
        free(string4);
        free(vectstring2);
        
#endif

    } else {
        char color;
        char marca;
        
        color = select_color(idp % 8);
        marca = select_marca(idp);
        
        matlab_plot_file(exp1,exp1.test.output_graph, exp1.test.output_graph,&color,2, &marca, 0, 0, NPROC,1,1,0);


    }
    
    
    
}


void initoutputvars_(void *exp1_){
    experiment_total *exp1;        
    exp1 = (experiment_total *) exp1_;

    output_struct *output;
    
    output = exp1->output;
    output->point_counter = 0;
    output->point1=0;
    output->oldbest=DBL_MAX;
    output->st1=0.0;
    output->st2=0.0;
    output->st3=0.0;
    
    
    
}



void updateresultsandprint_(void *exp1_, void *result_, double *totaltime, long *evaluation, double *fx, double *xbest) {
    int idp, NPROC, D; 
    int i, indexvector;
    double auxbest;
    result_solver *result;
    output_struct *output;
    local_solver *local_s;
    experiment_total *exp1;
    double st3;
    double *vectorbestx,*vectorbest,*bestglobalx,bestglobal;
    exp1 = (experiment_total *) exp1_;


    st3 = 0.0;
    idp = exp1->execution.idp;
    NPROC = exp1->execution.NPROC;
    D = exp1->test.bench.dim;
    result = (result_solver *) result_;
    output =  exp1->output;
    local_s = exp1->ls;
    double totalL, sucessL;



#ifdef MPI2
    MPI_Reduce(&(local_s->total_local), &totalL, 1, MPI_DOUBLE, MPI_SUM, 0, exp1->execution.topology.comunicator);
    MPI_Reduce(&(local_s->sucess_local), &sucessL, 1, MPI_DOUBLE, MPI_SUM, 0, exp1->execution.topology.comunicator);
    MPI_Reduce(&(output->st3), &st3, 1, MPI_DOUBLE, MPI_SUM, 0, exp1->execution.topology.comunicator);
       
    if (idp == 0) {
            local_s->total_local = totalL / (double) NPROC;
           local_s->sucess_local = sucessL/ (double) NPROC;
            output->st3 = st3 / (double) NPROC;
    }
        
    MPI_Bcast(&(local_s->total_local), 1, MPI_DOUBLE, 0, exp1->execution.topology.comunicator);
    MPI_Bcast(&(local_s->sucess_local), 1, MPI_DOUBLE, 0, exp1->execution.topology.comunicator);
    MPI_Bcast(&(output->st3), 1, MPI_DOUBLE, 0, exp1->execution.topology.comunicator);
            
    vectorbestx = (double *) malloc(NPROC*(D)*sizeof(double));
    vectorbest = (double *) malloc(NPROC*sizeof(double));
    bestglobalx = (double *) malloc((D)*sizeof(double));
    MPI_Gather(xbest,D,MPI_DOUBLE,vectorbestx,D,MPI_DOUBLE,0,exp1->execution.topology.comunicator);
    MPI_Gather(fx,1,MPI_DOUBLE,vectorbest,1,MPI_DOUBLE,0,exp1->execution.topology.comunicator);
        
    if (idp == 0) {
            auxbest = DBL_MAX;
            indexvector = -1;
            for (i=0;i<NPROC;i++) {
                printf("vectorbest[%d]- %.20lf\n",i,vectorbest[i]);
                if ( vectorbest[i] < auxbest ) {
                    auxbest = vectorbest[i];
                    indexvector = i;
                }
            }
          
            bestglobal=auxbest;
	    for (i=0;i++;i<D)
                bestglobalx[i] = vectorbestx[indexvector*(D)+i];     
    }
    MPI_Bcast(bestglobalx, D, MPI_DOUBLE, 0, exp1->execution.topology.comunicator);
    MPI_Bcast(&bestglobal, 1, MPI_DOUBLE, 0, exp1->execution.topology.comunicator);
    
    
    if ((*result).best_value >= bestglobal) {
            (*result).best_value = bestglobal;
    }
        (*result).time_value = (*result).time_value + *totaltime;
        (*result).eval_value = (*result).eval_value + *evaluation;  
        
        print_end_file_(exp1,bestglobalx,&bestglobal,result);
        
        free(vectorbestx);
        vectorbestx=NULL;
        free(vectorbest  );
        vectorbest=NULL;
        free(bestglobalx  );
        bestglobalx=NULL;
        
        MPI_Barrier(MPI_COMM_WORLD);
        
        
#else 
    
        (*result).time_value = (*result).time_value + *totaltime;
        (*result).eval_value = (*result).eval_value + *evaluation;

        print_end_file_(exp1,xbest,fx,result);
        
        
        if ((*result).best_value >= *fx) {
            (*result).best_value = *fx;
        }
#endif
        
        
    
}



/**
 * @brief this function gathers the different results of all processors in 
 * the master, and then the master diffuses this information to the slaves.
 * @param exp1_ main struct experiment_total.
 * @param result_ result struct.
 * @param totaltime total time spents by the program.
 * @param evaluation total number of evaluations spents by the program.
 * @param fx value of the objective function of the best solution 
 * for each slave.
 * @param xbest vector of the best solution for each slave.
 * @param totaliter otal iteration spents by the solver.
 * @param timevtr time to reach to VTR.
 */
/* EVALUATIONS THE RUN-TIME GUARD SKIPPED, summed over the processes.
 *
 * Per process the count lives in ls_budget.c and is cleared once per run by
 * budget_global_reset; the run-wide number is only known after the reduce in
 * updateresultsess_ below, which is also where EVALUATION FAILED is summed, so
 * it is kept here for printresults_end to report. Its own line, not folded into
 * TOTAL EVALUATIONS or EVALUATION FAILED: a skipped point is not an evaluation
 * that happened and not an evaluation that failed -- it is an evaluation the
 * budget did not allow -- and counted as either it swamps the column (PEtab
 * v4.0.0 at maxtime 120: 110,335 skips against ~2,313 real evaluations). */
static long skipped_run_total = -1;

/* Back to "no run-wide number yet". A BBOB suite runs many problems and many
   repetitions in ONE process, and this is a file static: left standing, run 2
   reported run 1's reduced total -- and, worse, noevaluablepointabort_ and the
   sequential build read it through skipped_evaluations() DURING run 2, where
   -1 is what makes them fall back to this process's live count. Cleared per
   run from main_file.c, beside budget_global_reset, which clears the per
   process counter this one is summed from. */
void output_skipped_reset(void) { skipped_run_total = -1; }

/* The run-wide count once the reduce below has produced one; this process's own
   count until then -- the sequential build, and noevaluablepointabort_, which
   ends the run before updateresultsess_ is ever reached. */
static long skipped_evaluations(void)
{
    return (skipped_run_total >= 0) ? skipped_run_total : ls_budget_skipped_count();
}

void updateresultsess_(void *exp1_, void *result_, double *totaltime, long *evaluation, double *fx, double *xbest,
        double *totaliter, double *timevtr) {
    int idp, NPROC, D; 
    int i, indexvector;
    double auxbest;
    result_solver *result;
    output_struct *output;
    local_solver *local_s;
    experiment_total *exp1;
    double st3;
    double *vectorbestx,*vectorbest,*bestglobalx,bestglobal;
    long fails;
    exp1 = (experiment_total *) exp1_;
    /* <log_search> 1: xbest is the method's point in the sampling space; the results get its natural image (E). */
    xbest = hpcopt_sampling_output_point(exp1->test.bench.sampling, xbest, exp1->test.bench.dim);

    sleep(2);
    st3 = 0.0;
    idp = exp1->execution.idp;
    NPROC = exp1->execution.NPROC;
    D = exp1->test.bench.dim;
    result = (result_solver *) result_;
    output =  exp1->output;
    local_s = exp1->ls;
    double totalL, sucessL;



#ifdef MPI2
    MPI_Reduce(&(local_s->total_local), &totalL, 1, MPI_DOUBLE, MPI_SUM, 0, exp1->execution.topology.comunicator);
    MPI_Reduce(&(local_s->sucess_local), &sucessL, 1, MPI_DOUBLE, MPI_SUM, 0, exp1->execution.topology.comunicator);
    MPI_Reduce(&(output->st3), &st3, 1, MPI_DOUBLE, MPI_SUM, 0, exp1->execution.topology.comunicator);
    MPI_Reduce(&(exp1->execution.failevals), &fails, 1, MPI_LONG, MPI_SUM, 0, exp1->execution.topology.comunicator);   
    exp1->execution.failevals = fails;
    {   /* the guard-skipped evaluations of the run, summed the same way */
        long skipped_local = ls_budget_skipped_count(), skipped_sum = 0;
        MPI_Reduce(&skipped_local, &skipped_sum, 1, MPI_LONG, MPI_SUM, 0,
                   exp1->execution.topology.comunicator);
        MPI_Bcast(&skipped_sum, 1, MPI_LONG, 0, exp1->execution.topology.comunicator);
        skipped_run_total = skipped_sum;
    }
    if (idp == 0) {
            local_s->total_local = totalL / (double) NPROC;
           local_s->sucess_local = sucessL/ (double) NPROC;
            output->st3 = st3 / (double) NPROC;
    }
        
    MPI_Bcast(&(local_s->total_local), 1, MPI_DOUBLE, 0, exp1->execution.topology.comunicator);
    MPI_Bcast(&(local_s->sucess_local), 1, MPI_DOUBLE, 0, exp1->execution.topology.comunicator);
    MPI_Bcast(&(output->st3), 1, MPI_DOUBLE, 0, exp1->execution.topology.comunicator);
    MPI_Bcast(&(exp1->execution.failevals), 1, MPI_LONG, 0, exp1->execution.topology.comunicator);
    
    vectorbestx = (double *) malloc(NPROC*(D)*sizeof(double));
    vectorbest = (double *) malloc(NPROC*sizeof(double));
    bestglobalx = (double *) malloc((D)*sizeof(double));
    MPI_Gather(xbest,D,MPI_DOUBLE,vectorbestx,D,MPI_DOUBLE,0,exp1->execution.topology.comunicator);
    MPI_Gather(fx,1,MPI_DOUBLE,vectorbest,1,MPI_DOUBLE,0,exp1->execution.topology.comunicator);
       
    (*result).iterations_value =  *totaliter;
    /* THE RUN-WIDE TIME TO VTR, ON EVERY RANK.
       printcheckvtr_ stamps the time on the rank that first beats the target
       and leaves DBL_MAX on every other rank, and each MPI method then reduces
       that with returnminelement -- which is an MPI_Reduce to root 0, so only
       rank 0 came out of it with an answer. That was enough for what reads the
       field today (printresults_end and both merges run on rank 0), and it is
       the reason the "TOTAL TIME TO REACH VTR : not reach" line is right there:
       the gathered value does reach the rank that prints it.
       It is not enough for the field to MEAN anything, though. Off root the
       argument that arrives here was, until the companion fix in
       create_results, an uninitialised REAL; it is now DBL_MAX, and this
       reduction makes result.time_vtr_value the same run-wide number on every
       rank instead of an answer on one rank and a sentinel on the others.
       MPI_MIN is the reduction the sentinel asks for -- the earliest moment any
       rank reached the target, DBL_MAX only when none did -- and it is
       idempotent over a value the Fortran has already reduced.
       The caller's *timevtr is left alone: it is that rank's own reading and
       the Fortran side goes on using it as such. */
    {
        double vtr_local = *timevtr;
        double vtr_run   = DBL_MAX;
        MPI_Reduce(&vtr_local, &vtr_run, 1, MPI_DOUBLE, MPI_MIN, 0,
                   exp1->execution.topology.comunicator);
        MPI_Bcast(&vtr_run, 1, MPI_DOUBLE, 0, exp1->execution.topology.comunicator);
        (*result).time_vtr_value = vtr_run;
    }
    if (idp == 0) {
            /* Seeded from the first finite entry, not from rank 0.
               Every comparison against a NaN is false, so a NaN in
               vectorbest[0] used to survive the entire scan: the run reported
               that rank's x as the global best and threw away the finite
               results the other ranks had found, and `best_value >= bestglobal`
               below was false too, leaving best_value at its DBL_MAX
               initialisation. Non-finite entries are skipped rather than
               compared against. */
            auxbest = vectorbest[0];
            indexvector = -1;
            for (i=0;i<NPROC;i++) {
                if (!isfinite(vectorbest[i])) continue;
                if (indexvector < 0 || vectorbest[i] < auxbest) {
                    auxbest = vectorbest[i];
                    indexvector = i;
                }
            }
            if (indexvector < 0) {   /* nobody came back with a finite value */
                auxbest = vectorbest[0];
                indexvector = 0;
            }
          
            bestglobal=auxbest;
            memmove(bestglobalx,&vectorbestx[indexvector*(D)],D*sizeof(double));     
    }
    MPI_Bcast(bestglobalx, D, MPI_DOUBLE, 0, exp1->execution.topology.comunicator);
    MPI_Bcast(&bestglobal, 1, MPI_DOUBLE, 0, exp1->execution.topology.comunicator);
    
    
    if ((*result).best_value >= bestglobal) {
            (*result).best_value = bestglobal;
    }
    
    
        (*result).time_value = (*result).time_value + *totaltime;
        (*result).eval_value = (*result).eval_value + *evaluation;  
        
        MPI_Barrier(MPI_COMM_WORLD);        
        print_end_file_(exp1,bestglobalx,&bestglobal,result);
        sleep(2);
        MPI_Barrier(MPI_COMM_WORLD);

        memmove(result->bestx_value, bestglobalx, D*sizeof(double));
        
        free(vectorbestx);
        vectorbestx=NULL;
        free(vectorbest);
        vectorbest=NULL;
        free(bestglobalx);
        bestglobalx=NULL;
        
        
        
#else 
    
        (*result).time_value = (*result).time_value + *totaltime;
        (*result).eval_value = (*result).eval_value + *evaluation;
        (*result).iterations_value = (double) *totaliter;
        /* No (int) cast: time_vtr_value is a double, the cast threw away the
           fractional part, and printresults_end below tests it against DBL_MAX
           to decide whether the target was reached -- a value no int can hold.
           The MPI branch above already assigns it unconverted. */
        (*result).time_vtr_value = *timevtr;
    
        print_end_file_(exp1,xbest,fx,result);
	
        for (i=0;i<D;i++) (*result).bestx_value[i] = xbest[i];

        if ((*result).best_value >= *fx) {
            (*result).best_value = *fx;
        }
#endif
        
        
    
}




int updateresultsrandomsearch_(void *exp1_, void *result_, double *totaltime, double *evaluation, double *best ) {
    result_solver *result;

    result = (result_solver *) result_;
    (*result).time_value = (*result).time_value + *totaltime;
    (*result).eval_value = (*result).eval_value + *evaluation;
    (*result).best_value = *best;

   
    return 1;
}




void init_message(int NPROC, experiment_total *exp, int NTHREAD) {
    const char *namealg,*nameversionalg,*nametopologyalg,*namels;
    int idsolver;
 
    idsolver = getnumversion(exp);
    namealg  = getname(exp);

    nameversionalg = getversioness(idsolver);
    nametopologyalg = gettopologyess(idsolver);
    namels = getlsess(exp);

    printf("\n\n=====================================================\n");
    printf("== PARALLEL SACESS OPTIMIZATION LIBRARY =============\n");
    printf("=====================================================\n\n");  
    
    printf("************ GENERAL INFORMATION ********************\n\n");

    printf("* SOLVER :: %s\n", namealg);
    printf("    Solver version : %s\n", nameversionalg);
    printf("    Topology       : %s\n", nametopologyalg);    
    printf("    Max.Evals      : %.1lf\n", (*exp).test.max_eval );
    printf("    Max.Time(s)    : %.1lf\n", (*exp).test.maxtime );
    
    if ( exp[0].test.local_search == 0) {
        /* "none" takes no argument; namels was left over from the %s
           branch below and was evaluated and thrown away. */
        printf("    Local Solver   : none\n");
    } else {
        printf("    Local Solver   : %s\n", namels);
    }
    if (exp[0].test.n_run > 1)
        printf("    Num. Runs      : %d\n", exp[0].test.n_run);
    printf("\n");
    printf("* TOTAL PROCESSORS USED :: %d\n", NPROC*NTHREAD);
    printf("    Number of MPI proc.                : %d\n", NPROC);
    printf("    Number of openMP threads per proc. : %d\n\n", NTHREAD);
}



void suite_run_header(const char *family, int fn, int run, int n_run,
                      double VTR, double max_eval, double maxtime) {
    printf("\n===========================================\n");
    printf("====== %s f%02d (%d / %d) ", family ? family : "SUITE",
           fn, run, n_run);
    printf("==================\n");
    printf("===========================================\n");
    printf("====== VALUE TO REACH    : %.10lf\n", VTR);
    printf("====== MAX EVALS PER RUN : %.1lf\n", max_eval);
    printf("====== MAX TIME PER RUN  : %.0lf\n", maxtime);
    printf("===========================================\n\n");
    fflush(stdout);
}

void bechmark_message(experiment_total *exp, const char *name) {
    int is_bbob = (strstr(exp->test.bench.type, "BBOB_suite") != NULL);
    printf("* TYPE OF BENCKMARK :: %s\n\n", (*exp).test.bench.type);
    printf("    Name                     : %s\n", name);
    printf("    Number of parameters     : %d\n\n", (*exp).test.bench.dim);
    if (!is_bbob) {
        /* %.17g, not %.10lf: a target is any double. With %.10lf the PEtab
           library's default (-DBL_MIN until 2026-10-23) printed as
           -0.0000000000, a default of 0, and the campaigns' -1e100 or a
           -DBL_MAX default as a 100- to 309-digit integer; %.17g reads back
           exactly in a few characters. */
        printf("    Value To Reach           : %.17g\n", (*exp).test.VTR);
        printf("    [DEFAULT] Value To Reach : %.17g\n\n", (*exp).test.VTR_default);
    }
    printf("************ SLAVE INFORMATION ********************\n");
}



void graphs_message(experiment_total *exp) {
    int idsolver;
    char *m1,*m2,*m3;

    if (exp == NULL) return;

    /* sizeof(m1) is the size of the POINTER (8), not of a char: this asked for
     * 16000 bytes to hold 2000. Harmless but misleading, and it hid how much
     * room these buffers really have -- which is what the copies below need. */
    m1=(char *) calloc(2000,sizeof(char));
    m2=(char *) calloc(2000,sizeof(char));
    m3=(char *) calloc(2000,sizeof(char));
    if (m1 == NULL || m2 == NULL || m3 == NULL) {
        free(m1); free(m2); free(m3);
        return;
    }

    printf("\n************ GRAPHS GENERATED ***********************\n\n");
    copy_without_suffix(m1, 2000, (const char *) exp->test.output_path, 0);
    printf(" GRAPH PATH               : %s\n", m1);
    printf(" CONVERGENCE GRAPH MATLAB : %s/convergence_id*.csv.m\n", m1);
    printf(" CONVERGENCE GRAPHs CSV   : %s/convergence_id*.csv\n", m1);
#ifdef MPI2
    idsolver = getnumversion(exp);
    copy_without_suffix(m2, 2000, (const char *) exp->test.output_gant_log, 5);
    printf(" GANTT CHART MATLAB       : %s/gantt.m\n", m1);
    printf(" GANTT CHARTs CSV         : %s*.csv\n", m2);

    if (idsolver == 3) {
        copy_without_suffix(m3, 2000, (const char *) exp->test.log_percentage, 4);
    printf(" PERCENTAGE GRAPH MATLAB  : %s.m\n", m3);
    printf(" PERCENTAGE GRAPH CSV     : %s.csv\n\n\n", m3);
    }
#endif
    free(m1);
    free(m2);
    free(m3);
}


void printresults_(void *exp1_, double *fx, long *evals, double *totaltime, double *timeVTR, double *iter) {
    experiment_total *exp1;
    exp1 = (experiment_total *) exp1_;
        
   // printf("- fx evals totaltime timeVTR iter evalfails\n");
   // printf("tab %.20f %ld %lf %lf %lf %ld\n", *fx, *evals, *totaltime, *timeVTR, *iter, exp1->execution.failevals);	

}



void printstatemaster_(double *BKS, double *time){
    printf("[MASTER] Best Known Solution fx = %.10lf -- CURRENT TIME %lf\n", *BKS, *time);
}


/* Did this run come back with a cost at all?
 *
 * result.best_value starts at DBL_MAX (init_result_data) and updateresultsess_
 * only ever lowers it, so it is still DBL_MAX exactly when no evaluation
 * produced a usable value -- every one of them failed, or the guard skipped
 * them all. NaN is covered too: a NaN never satisfies `best_value >= x`, so it
 * can survive the update the same way. */
int run_found_no_evaluable_point(result_solver result) {
    return hpcopt_evaluation_failed(result.best_value);
}

/* No point of the initial population could be evaluated: create_refset calls
 * this instead of building a reference set of length 0. See the comment there
 * for what the empty set used to do.
 *
 * MPI_Abort rather than exit(): the cooperating processes are sitting in
 * collectives this one will never reach, so exit() would leave the job to die
 * of a deadlock or of whatever the first orphaned collective raises, and mpirun
 * would report that instead of this. 48 is the next free code after the
 * ERROR[nn] validator exits in include/error/def_errors.h (1-45 taken, 46
 * reserved for the NIST log_scale refusal, 47 fides.gn/fidesc.gn). */
void noevaluablepointabort_(void *exp_)
{
    experiment_total *exp1 = (experiment_total *) exp_;

    /* FROM THE COUNTERS, exactly as printresults_end does it. "every objective
       evaluation of the run failed" was an assertion, and it is false for the
       run this line most often describes: the budget guard refuses points
       without ever running the objective, so nothing failed and N points were
       never evaluated.
       PER RANK, both numbers. This path runs before updateresultsess_, so
       nothing has been reduced yet: failevals is this process's own count and
       skipped_evaluations() falls back to this process's own count. The
       identically named lines in printresults_end are run-wide totals, and
       printing the two under the same label made them look comparable. */
    printf("\nRESULT                  : no evaluable point found"
           " (%ld evaluations failed on this rank, %ld refused by the time"
           " guard, none succeeded)\n",
           exp1->execution.failevals, skipped_evaluations());
    printf("EVALUATION FAILED (this rank) : %ld\n", exp1->execution.failevals);
    /* "BUDGET GUARD", not "TIME GUARD": the guard refuses points for either
       reason, and on a finite <maxevaluation> the evaluation half is the one
       that fires. The old name told a run that had spent its evaluations
       that it had run out of time. */
    printf("EVALUATIONS REFUSED BY THE BUDGET GUARD (time or evaluations, this rank) : %ld\n",
           skipped_evaluations());
    fflush(stdout);
    fprintf(stderr, "%s\n", error48);
    fflush(stderr);
#ifdef MPI2
    MPI_Abort(MPI_COMM_WORLD, 48);
#endif
    exit(48);
}

void printresults_end(experiment_total *exptotal, result_solver result) {
    double time;
    if (result.time_vtr_value == DBL_MAX )
        printf("\nTOTAL TIME TO REACH VTR : not reach\n");
    else 
        printf("\nTOTAL TIME TO REACH VTR : %lf\n", result.time_vtr_value);
        printf("TOTAL EVALUATIONS       : %ld\n", result.eval_value);
        printf("AVERAGE ITERATIONS      : %lf\n", result.iterations_value);
        printf("EVALUATION FAILED       : %ld\n", exptotal->execution.failevals);
        /* Its own line, and part of neither number above: the budget guard
           refused these points, so no objective ran and nothing failed.
           See skipped_run_total. */
        printf("EVALUATIONS REFUSED BY THE BUDGET GUARD (time or evaluations) : %ld\n", skipped_evaluations());
    /* Say it once, plainly, and stop claiming a target was met. Everything
       below prints result.best_value as though it were an answer; when every
       evaluation failed it is the DBL_MAX the result struct was initialised
       with, and the "time to reach VTR" line above it used to report a target
       reached on a run that never evaluated anything. main_file.c turns this
       same condition into exit code 48. */
    if (run_found_no_evaluable_point(result)) {
        /* FROM THE COUNTERS, not from an assumption. "every objective
           evaluation failed" is false for the run this line most often
           describes: the budget guard refuses points without running the
           objective, so nothing failed and N evaluations were never made. Both
           numbers are printed above; say which is which here too. */
        printf("\nRESULT                  : no evaluable point found"
               " (%ld evaluations failed, %ld refused by the time guard,"
               " none succeeded)\n",
               exptotal->execution.failevals, skipped_evaluations());
        printf("f-%d DIM %d fbest: none -- numevals (%ld) -- iter %lf\n",
            exptotal[0].test.bench.current_bench,
            exptotal[0].test.bench.dim,
            result.eval_value,
            result.iterations_value);
        return;
    }

    if (result.time_vtr_value == DBL_MAX ){
        printf("\nf-%d DIM %d fbest: %.20lf < ftarget %.20lf numevals (%ld) -- time VTR -> not reach -- iter %lf\n",
            exptotal[0].test.bench.current_bench,
            exptotal[0].test.bench.dim,
                        result.best_value,
                        exptotal[0].test.VTR,
                        result.eval_value,
                        result.iterations_value);
    } else {
        printf("\nf-%d DIM %d fbest: %.20lf < ftarget %.20lf numevals (%ld) -- time VTR -> %lf -- iter %lf\n",
            exptotal[0].test.bench.current_bench,
            exptotal[0].test.bench.dim,
                        result.best_value,
                        exptotal[0].test.VTR,
                        result.eval_value,
                        result.time_vtr_value,
                        result.iterations_value);        
    }
}



/**
 * @brief this function generate a convergence MATLAB graph with the files of 
 * all slaves.
 */
void plot(experiment_total *exptotal) {
    int NPROC,id;
    int idsolver;

    convergence_csv_close();   /* every rank, before the root reads the CSVs */
    
    if (exptotal->test.output == 1) {
        idsolver = getnumversion(exptotal);
        NPROC=1;
        id=0;
#ifdef MPI2
        MPI_Comm_size(MPI_COMM_WORLD, &NPROC);
        MPI_Comm_rank(MPI_COMM_WORLD, &id);   

        if ((*exptotal).methodScatterSearch != NULL) {
            if ((idsolver == 1 ) ||
                (idsolver == 3)     
                    ) {
                plot_file_cess(*exptotal, 1, id, NPROC);	
            } else  {
                plot_file(*exptotal, 1, id, NPROC);
            }

        } else {
	    plot_file(*exptotal, 1, id, NPROC);
        }


#else 
        plot_file(*exptotal, 0, id,1);
#endif
    }
}
    






/* HPCOPT_SHADE_NP0 (experimental; src/method_module/shade_np0.c): the initial
   population shade took from the environment instead of its 18*nvar rule, said
   in the logfile next to the stdout line shade.f90 prints. shade.f90 calls this
   after initprintfile_, and only when the override is in force, so an unset
   variable leaves the logfile byte for byte what it was; a run with no logfile
   (<verbose> 0, <logfile> 0, no output at all) writes nothing. */
void printshadenp0_(void *exp1_, int *np0)
{
    experiment_total *exp1 = (experiment_total *) exp1_;
    FILE *p3;

    if (exp1 == NULL || np0 == NULL || exp1[0].test.output != 1) return;
    p3 = hpcopt_open_log(exp1);
    if (p3 == NULL) return;
    fprintf(p3, "NP0 = %d (HPCOPT_SHADE_NP0)\n", *np0);
    fclose(p3);
}
