/**
 * @file main_file.c
 * @author David R. Penas
 * @brief This is the main file of the program.
 */

#include <stdio.h>
#include <configuration.h>
#include <string.h>
#include <stdlib.h>
#include <errno.h>
#include <sys/stat.h>
#include <structure_paralleltestbed.h>
#include <input_module.h>
#include <output.h>
#include <output_hdf5.h>
#include <output_json.h>
#include <output_files.h>
#include <anytime.h>
#include <float.h>
#include <example.h>
#include <setup_benchmarks_HPC.h>
/* The ERROR[nn] refusals below go out with fprintf(stderr), never with
   perror: none of them reports a failed libc call, so the ": <strerror(errno)>"
   perror appends is whatever an unrelated call left in errno -- it read
   ": Success" on every validator message. See the comment on error48 in
   def_errors.h. The numbers are untouched: ERROR[nn] is also the exit code. */
#include <def_errors.h>
#include "solversinterface.h"
#include "ls_budget.h"
#include <dump_config.h>
	#include <benchmark_cellcycle_petab_dl.h>
#ifdef MPI2
        #include <mpi.h> 
#endif

#ifdef OPENMP
        #include <omp.h>
#endif


/* 1 WHEN EVERY RANK'S ANYTIME RECORD IS WHOLE in what its writers wrote: no row
   was left in the text file alone (the arrays could not grow) and no writer
   failed to write the rows (hpcopt_anytime_complete). The drop of
   merge_and_drop_outputs removes the record's text files only then. A
   collective under MPI: every rank calls it, right before the barrier that
   precedes the merge, in both run loops. */
static int anytime_record_whole(void)
{
    int whole = hpcopt_anytime_complete();
#ifdef MPI2
    MPI_Allreduce(MPI_IN_PLACE, &whole, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
#endif
    return whole;
}

/* THE TWO MERGES, THE PARTIAL-MERGE REPORT AND THE DETAIL-FILE DROP, in the one
   order in which they are ever done. Four call sites carried a copy of this --
   MPI and sequential, single run and BBOB suite -- and a rule that has to hold
   for both formats should not be written out four times.

   THE DROP RULE IS `merged == nproc`, FOR EVERY FORMAT THAT WAS ASKED FOR.
   It used to be `h5_merged > 0 || json_merged > 0`, which takes a PARTIAL merge
   as full evidence: with <detail_output>0, a merge that took ranks 0 and 1 and
   skipped rank 2 deleted every rank CSVs and every logfile_id*, although rank
   2 data was then inside no file at all. A merge is permission to delete the
   copies it actually made, and nothing more.

   A format that was not requested is not consulted, so a <json_output>1
   <hdf5_output>0 run still drops its CSVs on a complete JSON merge. A partial
   merge of a requested format keeps everything and says on stderr which ranks
   are missing and why.

   The parts present BEFORE the merges are recorded because a merge unlinks
   exactly the parts it took: without that picture a rank that was merged and a
   rank that never wrote a part cannot be told apart afterwards. */
static void merge_and_drop_outputs(const char *rundir, int nproc,
                                   result_solver *result, experiment_total *exp,
                                   int anytime_whole)
{
    unsigned char *h5_before   = NULL;
    unsigned char *json_before = NULL;
    /* REQUESTED, not enabled. h5out_enabled()/jsonout_enabled() go to 0 on
       any write failure, while both merges below run on
       `enabled || requested`; asking the wrong question here meant a run
       that asked for a format and then lost a part skipped that format's
       partial-merge warning -- on the one path where a part really is
       missing. */
    int h5_on   = h5out_requested();
    int json_on = jsonout_requested();
    int h5_merged, json_merged, h5_full, json_full;

    if (nproc < 1) nproc = 1;
    if (h5_on) {
        h5_before = (unsigned char *) calloc((size_t) nproc, 1);
        output_scan_parts(rundir, nproc, ".h5", h5_before);
    }
    if (json_on) {
        json_before = (unsigned char *) calloc((size_t) nproc, 1);
        output_scan_parts(rundir, nproc, ".json", json_before);
    }

    /* Both return the NUMBER OF PARTS they folded in, and both abandon the
       whole merge -- removing the half-written results file, unlinking no
       part and returning 0 -- on any splice, write or close failure. That
       is what makes `merged == nproc` a completeness test and not a
       headcount: a merge that spliced every part and then failed to close
       the file reports 0, not nproc. */
    h5_merged   = h5out_merge(rundir, nproc, result, exp);
    json_merged = jsonout_merge(rundir, nproc, result, exp);

    h5_full   = !h5_on   || (h5_merged   == nproc);
    json_full = !json_on || (json_merged == nproc);

    if (!h5_full)
        output_report_partial_merge(rundir, nproc, ".h5", "results.h5",
                                    h5_before, h5_merged);
    if (!json_full)
        output_report_partial_merge(rundir, nproc, ".json", "results.json",
                                    json_before, json_merged);

    /* <detail_output>0 with a single-file format asked for means "one
       self-contained file". The CSVs had to exist during the run so the merge
       could fold them into the workers; now that every rank of them is inside
       a merged file, they go. */
    if (exp->test.detail_output == 0 && (h5_on || json_on)
        && h5_full && json_full && (h5_merged > 0 || json_merged > 0)) {
        /* ...except the anytime record's text files when some rank's record is
           not whole in them (anytime_record_whole): they are then the only copy
           of the rows the merged files lack. */
        if (!anytime_whole)
            fprintf(stderr, "[WARN] %s: the anytime record is not whole in the merged files; "
                            "anytime_id<N>.csv kept\n", rundir);
        output_drop_detail_files(rundir, nproc, !anytime_whole);
    }

    free(h5_before);
    free(json_before);
}

/* THE OUTPUT DIRECTORY, OR THE RUN STOPS.
 *
 * The four mkdir() calls of the suite loop below discarded their return value.
 * mkdir is the first thing that touches the filesystem in every repetition of
 * every function, so it is also the first thing a full quota refuses: task 6.3
 * met EDQUOT here and the sweep ran to completion, printed its banners, and
 * exited 0 having written nothing at all. A run that produced no output must
 * not look like a run that produced empty output.
 *
 * EEXIST IS NOT A FAILURE and is the ordinary case -- p<N> already exists for
 * every repetition after the first. It is accepted only after stat() confirms
 * the name really is a directory: a plain file in the way would let this
 * function pass and every later open() in that directory fail one by one.
 *
 * Under MPI only rank 0 creates, and it is followed by a barrier, so a plain
 * exit() here would leave the other ranks waiting in that barrier until the
 * queue wall killed the step. MPI_Abort ends the whole job with the code.
 * ERROR[52], strerror(errno) and the path, because WHICH refusal it was is the
 * only part a user can act on. */
static void ensure_output_dir(const char *path, int id)
{
    struct stat st;

    if (mkdir(path, 0777) == 0) return;

    if (errno == EEXIST) {
        if (stat(path, &st) == 0 && S_ISDIR(st.st_mode)) return;
        fprintf(stderr, "%s\n", error52);
        fprintf(stderr, "*\t[rank %d] %s exists and is not a directory\n",
                id, path);
    } else {
        fprintf(stderr, "%s\n", error52);
        fprintf(stderr, "*\t[rank %d] mkdir(%s): %s\n",
                id, path, strerror(errno));
    }
    fflush(stderr);
#ifdef MPI2
    MPI_Abort(MPI_COMM_WORLD, 52);
#endif
    exit(52);
}


int main(int argc, char** argv) {
    if (argc > 1 && __builtin_strcmp(argv[1], "--derivcheck-petab") == 0) { extern int run_derivcheck_petab(int,char**); return run_derivcheck_petab(argc, argv); }
    if (argc > 1 && __builtin_strcmp(argv[1], "--derivcheck-flags") == 0) { extern int run_derivcheck_flags(int,char**); return run_derivcheck_flags(argc, argv); }
    if (argc > 1 && __builtin_strcmp(argv[1], "--derivcheck") == 0) { extern int run_derivcheck_amigo(int,char**); return run_derivcheck_amigo(argc, argv); }
    if (argc > 1 && __builtin_strcmp(argv[1], "--derivcheck-vep") == 0) { extern int run_derivcheck_vep(int,char**); return run_derivcheck_vep(argc, argv); }
    if (argc > 1 && __builtin_strcmp(argv[1], "--derivcheck-nist") == 0) { extern int run_derivcheck_nist(int,char**); return run_derivcheck_nist(argc, argv); }
    /* One local search from an official NIST start point (src/localsolve_nist.c). */
    if (argc > 1 && __builtin_strcmp(argv[1], "--localsolve-nist") == 0) { extern int run_localsolve_nist(int,char**); return run_localsolve_nist(argc, argv); }
    /* Prints the parsed configuration and exits. Here, with the derivcheck
       modes and BEFORE MPI_Init, so that a dump can be taken from a plain
       shell over a directory of inputs without a launcher. */
    if (argc > 1 && __builtin_strcmp(argv[1], "--dump-config") == 0) { return run_dump_config(argc > 2 ? argv[2] : NULL, stdout); }
    int id, NPROC, error, i, NPROC_OPENMP;
    char *file, *path;
    experiment_total *exptotal;
    result_solver result;
    function func;
    int first, init;
    /* WHAT THE FAMILY SAYS ABOUT SWEEPING, and the only thing the loop below
       knows about which family it is. setup_benchmark_hpc overwrites it in
       full, including for the families that do not sweep; it is initialised
       here so that a future early exit between this point and that call cannot
       read it uninitialised. See include/setup_benchmarks_HPC.h. */
    suite_desc suite = { 0, 0, 0, NULL, NULL };
   
    
    #ifdef MPI2
        MPI_Init(&argc, &argv);
        MPI_Comm_size(MPI_COMM_WORLD, &NPROC);
        MPI_Comm_rank(MPI_COMM_WORLD, &id);          
    #else        
        id = 0;
        NPROC = 1;    
    #endif
        
// INPUT :
// path --> foreach RUN the path must be different
    if (argc < 3) {
        if (id == 0)
            printf(" ARG1 file_config PATH\n\n");
        return 0;
    }
        
    file = argv[1];
    if (argv[2] != NULL) {
        path = argv[2];
        petab_dl_set_output_path(argv[2]);
    }
    
// CREATE EXPTOTAL STRUCT
#ifdef OPENMP
#pragma omp parallel
    {
            NPROC_OPENMP = omp_get_num_threads();
    }

    /* calloc, not malloc: every field no one assigns is read by somebody.
       initTIME was measured against heap leftovers in the sequential build
       and hyper_log was passed to fopen as a path. Zeroing is one memset a
       run and it retires the whole class. */
    exptotal = (experiment_total *) calloc( NPROC_OPENMP, sizeof(experiment_total));
    init=1;
    for (i = 0; i < NPROC_OPENMP; i++) {
        // PARSE THE OPTIONS OF THE SOLVER
    	create_expetiment_struct(file, &(exptotal[i]), NPROC, id, path, init);
	init=0;
    }
    // INIT MESSAGE    
    if ( (id == 0) ) init_message(NPROC, &(exptotal[0]), NPROC_OPENMP );  
    // INIT BENCHMARK
    first=1;
    for (i = 0; i < NPROC_OPENMP; i++) {
        func = setup_benchmark_hpc(&(exptotal[i]), id, &first, &suite);
    }

    init_result_data(&result, exptotal[0].test.bench.dim);

#else
    exptotal = (experiment_total *) calloc(1, sizeof(experiment_total));
// PARSE THE OPTIONS OF THE SOLVER    
    init=1;
    create_expetiment_struct(file, exptotal, NPROC, id, path, init);
// INIT MESSAGE 
    NPROC_OPENMP=1;  
    
    if (id == 0) init_message(NPROC, &exptotal[0], NPROC_OPENMP ) ;
// INIT BENCHMARK
    first=1;
    
    func = setup_benchmark_hpc(exptotal,id,&first,&suite);
    
    
// INIT RESULT STRUCT    
    init_result_data(&result, exptotal->test.bench.dim);
    
#endif    
    
    h5out_configure(exptotal->test.hdf5_output);   /* enable HDF5 output from XML <hdf5_output> */
    jsonout_configure(exptotal->test.json_output); /* and JSON from <json_output> */

    /* Arms the global time/evaluation guard for this run. See ls_budget.c. */
    budget_global_reset();
    /* and the run-wide total it feeds, which output.c caches across runs. */
    output_skipped_reset();

    int no_evaluable_point = 0;

    /* THE PREDICATE IS THE DESCRIPTOR, NOT THE NAME OF THE FAMILY. It used to
       be is_bbob_suite(type), which is why `typebench nist_suite` reached this
       line, was told it was not a suite, and solved problem 1 alone. */
    if (suite.next == NULL) {
// RUNNING THE SOLVER (single function)
        char single_run_dir[1024];
        strncpy(single_run_dir, exptotal->test.output_graph, sizeof(single_run_dir)-1);
        single_run_dir[sizeof(single_run_dir)-1] = '\0';
        h5out_set_rundir(single_run_dir);   /* HDF5 output dir (all ranks agree) */
        jsonout_set_rundir(single_run_dir); /* and the JSON part, same dir */
        hpcopt_anytime_begin_run(exptotal, single_run_dir); /* and the anytime record */
#ifdef MPI2
        MPI_Barrier(MPI_COMM_WORLD);
#endif
        if ( execute_Solver(exptotal, &result, func) == 0) {
            fprintf(stderr, "%s\n", error8);
        }
        /* No row is appended at maxtime any more (8f65fbc added one on every
           rank >= 1 of a time-bounded run; the 2024 curves end at their last
           improvement, and that is what this curve does again). The run's
           total time is /global/totaltime of results.h5 and results.json. */
        h5out_end(exptotal);   /* close this process HDF5 part (best + csv embeds) */
        jsonout_end(exptotal); /* and write this process JSON part, same moment */
        hpcopt_anytime_end_run(); /* both read its rows; its text file is closed */
        no_evaluable_point = run_found_no_evaluable_point(result);
        if (id == 0) {
            printsolution_(exptotal, &result.bestx_value[0], &result.best_value);
            printresults_end(exptotal,result);
        }
        plot(&exptotal[0]);
        if (id == 0) {
            graphs_message(exptotal);
        }
        /* The merge reads result_solver, which is only final once
           execute_Solver has returned and updateresultsess_ has reduced every
           process into it -- which is the same data printresults_end reports
           just above. */
        int anytime_whole = anytime_record_whole();   /* every rank: a collective */
#ifdef MPI2
        MPI_Barrier(MPI_COMM_WORLD);
        if (id == 0)
            merge_and_drop_outputs(single_run_dir, NPROC, &result, &exptotal[0], anytime_whole);
#else
        merge_and_drop_outputs(single_run_dir, 1, &result, &exptotal[0], anytime_whole);
#endif
    } else {
// RUNNING THE SOLVER (a benchmark family that sweeps: BBOB, NIST StRD, ...)
        int f, fn, f_start, f_end, r, n_run;
        char suite_base_path[1024];
        char prob_path[1200];
        char func_path[1250];
        strcpy(suite_base_path, exptotal->test.output_path);
        f_start  = suite.start;
        f_end    = suite.end;
        n_run    = exptotal->test.n_run;

        for (f = f_start; f <= f_end; f++) {
            fn = f - suite.dir_offset;

            /* THE FAMILY MOVES ITSELF ON. For BBOB that is one function of the
               same dimension; for NIST it is a different problem with its own
               box, its own start points, its own VTR and its own DIMENSION,
               which is why nothing below may assume the dimension it read
               before this call. Only exptotal[0] is ever handed to the solver
               (execute_Solver takes one experiment_total and the Fortran side
               receives a single C_PTR), so the copy that is moved on is the
               copy that is solved. */
            if (f > f_start)
                suite.next(exptotal, f);

            /* create problem directory p{fn} (once per function) */
            sprintf(prob_path, "%s/p%d", suite_base_path, fn);
#ifdef MPI2
            if (id == 0) ensure_output_dir(prob_path, id);
            MPI_Barrier(MPI_COMM_WORLD);
#else
            ensure_output_dir(prob_path, id);
#endif

            for (r = 1; r <= n_run; r++) {
                /* create run directory run{r:02d} */
                sprintf(func_path, "%s/run%02d", prob_path, r);
#ifdef MPI2
                if (id == 0) ensure_output_dir(func_path, id);
                MPI_Barrier(MPI_COMM_WORLD);
#else
                ensure_output_dir(func_path, id);
#endif
                /* output_graph is calloc(1000) and func_path is built as
                   "<base>/p%d/run%02d" over a 1024-byte base, so it can be
                   half as long again. An unbounded copy here ran at the top of
                   every run of every function. */
                if (strlen(func_path) >= 1000) {
                    printf("\n*\tERROR[45]: run directory path is too long: %s\n", func_path);
                    fprintf(stderr, "%s\n", error45);
                    exit(45);
                }
                memcpy(exptotal->test.output_graph, func_path, strlen(func_path) + 1);
                h5out_set_rundir(func_path);   /* uniform HDF5 dir for all ranks */
                jsonout_set_rundir(func_path); /* same for the JSON part */
                hpcopt_anytime_begin_run(exptotal, func_path); /* and the anytime record */

                if (f > f_start || r > 1) {
                    if (exptotal->test.log_output)     { free(exptotal->test.log_output);     exptotal->test.log_output = NULL; }
                    if (exptotal->test.result_output)  { free(exptotal->test.result_output);  exptotal->test.result_output = NULL; }
                    if (exptotal->test.log_percentage) { free(exptotal->test.log_percentage); exptotal->test.log_percentage = NULL; }
                    if (exptotal->test.output_gant_log){ free(exptotal->test.output_gant_log);exptotal->test.output_gant_log = NULL; }
                    /* hyper_log is calloc'd in the same initpath block as the
                       four above (output.c, the parallel branch) and was the
                       one of the five this reset did not free. initpath is set
                       to 1 two lines down, so the next run calloc's a new one
                       over the top of it: 1 KiB leaked per run per process, for
                       every run of every function of a BBOB sweep. */
                    if (exptotal->test.hyper_log)      { free(exptotal->test.hyper_log);      exptotal->test.hyper_log = NULL; }
                    exptotal->execution.initpath = 1;
                    exptotal->test.jfprint = 0;
                    exptotal->execution.failevals = 0;
                    /* and the global guard, whose call counter is compared
                       against maxfunevals: left standing, run 2 of a suite
                       would start with run 1 evaluations already spent. */
                    budget_global_reset();
                    output_skipped_reset();
                    /* and the JSON row buffer. jsonout_end already clears it
                       after writing, but a run that ended without reaching it
                       would otherwise carry its curve into the next one. */
                    jsonout_reset();
                    /* AFTER suite.next, NEVER BEFORE: bestx_value is dim
                       doubles wide and the dimension belongs to the problem
                       that is about to be solved, not to the one that just
                       was. NIST moves between 2 and 9 across its 27, so a
                       result struct sized before the move is either short --
                       a write past the end on every improvement of a wider
                       problem -- or long. suite.next runs at the top of the f
                       loop, this runs inside the r loop, so the order holds
                       for both f>f_start,r=1 and r>1. */
                    free(result.bestx_value);
                    init_result_data(&result, exptotal->test.bench.dim);
                }

                if (id == 0)
                    suite_run_header(suite.label, fn, r, n_run, exptotal->test.VTR,
                                     exptotal->test.max_eval, exptotal->test.maxtime);
#ifdef MPI2
                MPI_Barrier(MPI_COMM_WORLD);
#endif
                if (execute_Solver(exptotal, &result, func) == 0) {
                    fprintf(stderr, "%s\n", error8);
                }
                /* no maxtime row: see the single-run branch above */
                h5out_end(exptotal);   /* close this process HDF5 part */
                jsonout_end(exptotal); /* and write this process JSON part */
                hpcopt_anytime_end_run(); /* both read its rows; its text file is closed */
                /* One failed run in a suite is enough to fail the process. */
                if (run_found_no_evaluable_point(result)) no_evaluable_point = 1;
                if (id == 0) {
                    printsolution_(exptotal, &result.bestx_value[0], &result.best_value);
                    printresults_end(exptotal, result);
                    graphs_message(exptotal);
                }
                plot(&exptotal[0]);
                int anytime_whole = anytime_record_whole();   /* every rank: a collective */
#ifdef MPI2
                MPI_Barrier(MPI_COMM_WORLD);
                if (id == 0)
                    merge_and_drop_outputs(func_path, NPROC, &result, &exptotal[0], anytime_whole);
                /* THE DRAIN USED TO BE CALLED HERE. It now runs at the tail of
                   execute_Solver (src/method_module/solversinterface.c), which
                   is the same window -- every rank has torn its receives down
                   and none has posted the next solve's -- but is inherited by
                   every multi-solve path instead of by this one loop alone.
                   See suite_drain_stale_messages there. */
#else
                merge_and_drop_outputs(func_path, 1, &result, &exptotal[0], anytime_whole);
#endif
            }
        }
    }
    
// DESTROY EXP DATA       
    destroyexp(exptotal);

    #ifdef MPI2
        MPI_Finalize();
    #endif
 
    /* A run in which every objective evaluation failed produced no answer, so
       it must not look like a success to whatever queued it. 48 is the next
       free code after the ERROR[nn] validator exits in include/error/def_errors.h
       (1-45 taken, 46 reserved for the NIST log_scale refusal, 47 fides.gn/fidesc.gn). */
    if (no_evaluable_point) {
        /* fprintf, not perror: see the comment on error48 in def_errors.h. The
           counters that say WHY nothing was evaluable were already printed by
           printresults_end. */
        if (id == 0) {
            fprintf(stderr, "%s\n", error48);
            fflush(stderr);
        }
        return 48;
    }

    return (EXIT_SUCCESS);
}




