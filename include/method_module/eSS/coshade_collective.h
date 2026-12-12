#ifndef HPCOPT_COSHADE_COLLECTIVE_H
#define HPCOPT_COSHADE_COLLECTIVE_H
/* Bookkeeping of the collective initial evaluation of COSHADE. Rows
   0..n0-n_given-1 are to be evaluated; blocks leave from the head, the master
   claims single rows from the tail; they meet and the phase is over. */
typedef struct { int n0, n_given, block, head, tail, evaluated, claimed; } coshade_plan;
void coshade_plan_init(coshade_plan *p, int n0, int n_given, int block);
int  coshade_plan_next_block(coshade_plan *p, int *first, int *count);
int  coshade_plan_claim_tail(coshade_plan *p, int *row);
void coshade_plan_mark(coshade_plan *p, int first, int count);
int  coshade_plan_done(const coshade_plan *p);

/* -- telemetry (task 9) -----------------------------------------------------
   What the method did with its configuration, kept per process so that the two
   output writers can put it in results.h5 and results.json without either of
   them knowing anything about COSHADE. The printcoshade* functions of
   src/output/output.c fill the records as they write their log lines,
   h5out_end and write_part read them through the accessors, and
   coshade_telemetry_reset clears them once per run.

   OUTSIDE #ifdef MPI2 on purpose: the writers are compiled into every build,
   sequential ones included, and an accessor that only exists in the parallel
   build would not link. A sequential build simply has no records. */
#define COSHADE_SETTINGS_NCOL 15
#define COSHADE_SETTINGS_COLUMNS "iter,time,branch,balance,n2,n1,local_max_evals,bound_rule,solver_a,solver_b,profile,config_id,accept,r0,r1"
void coshaderecordsettings_(void *exp1_, int *iter, double *time, int *branch, double *buf12);
void coshaderecordreception_(void *exp1_, int *lineage, int *worst, int *discard, int *sent);
void coshade_telemetry_reset(void);
/* rows is nrows * COSHADE_SETTINGS_NCOL doubles, row-major; returns 0 (and
   leaves *rows NULL) when nothing was recorded, which is every saCeSS run. */
int  coshade_telemetry_settings(const double **rows, int *nrows);
int  coshade_telemetry_reception(int out[4]);
#endif
