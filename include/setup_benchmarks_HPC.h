#ifndef SETUP_BENCHMARKS_HPC_H
#define SETUP_BENCHMARKS_HPC_H

/* The guard is not decoration: suite_desc below DEFINES a struct, and a struct
   definition -- unlike the typedef that opens this file -- cannot be repeated
   in one translation unit. Every user of this header also needs
   structure_paralleltestbed.h first, for experiment_total. */

typedef void*(*function)(double*,void*);

extern void* examplefunction(double*,void*);
extern void* examplefunctionminlp(double*,void*);
extern void* fgeneric_noiseless(double*,void*);
extern void* fgeneric_noise(double*,void*);
extern void* evalSB_(double*,void*);

/* EVERYTHING THE SUITE LOOP IN src/main_file.c IS ALLOWED TO KNOW ABOUT A
   BENCHMARK FAMILY.  That loop used to ask four BBOB-shaped questions --
   is_bbob_suite, bbob_suite_f_start, bbob_suite_f_end, and "is this the noisy
   one, so that the directory number is f-100" -- which is why `typebench
   nist_suite` entered it, answered "no", and solved problem 1 alone.
   setup_benchmark_hpc fills this in instead: the family that knows its own
   range says so once, and the loop sweeps whatever it is handed.

   next == NULL IS THE PREDICATE.  A single-problem family leaves it NULL and
   the run takes the single-solve path; nothing else distinguishes the two.

   dir_offset exists because a run directory is named after the problem as the
   family numbers it for the user, and BBOB's noisy ids are the noiseless ones
   plus 100: p1..p30, not p101..p130. NIST numbers its 27 from 1 and leaves it
   at 0.

   label names the family in the per-run header (output.c, suite_run_header);
   it is printed, never compared.

   next(exp, id) must leave `exp` set up for `id` COMPLETELY -- including
   test.bench.dim, the box and test.VTR -- because the loop re-sizes the result
   struct from exp->test.bench.dim immediately afterwards. NIST's dimension
   moves between 2 and 9 across its 27 problems; BBOB's does not move at all,
   and both go through the same three lines. */
typedef struct suite_desc {
    int          start;       /* first benchmark id of the sweep            */
    int          end;         /* last id of the sweep, inclusive            */
    int          dir_offset;  /* run dir is p<id - dir_offset>              */
    const char  *label;       /* family name for the per-run header         */
    void       (*next)(experiment_total *exp, int id);  /* NULL => no sweep */
} suite_desc;

/* `suite` may be NULL for a caller that does not sweep; when it is not, it is
   fully overwritten -- a family that is not a suite zeroes it rather than
   leaving the caller's value standing. */
function setup_benchmark_hpc(experiment_total *, int, int *, suite_desc *);

/* BBOB suite helpers. The loop no longer calls them; setup_benchmark_hpc does,
   through bbob_fill_suite, so the two ranges stay written down exactly once. */
int  is_bbob_suite(const char *type);
int  bbob_suite_f_start(const char *type);
int  bbob_suite_f_end(const char *type);
void bbob_suite_next_function(experiment_total *exp, int f);

#endif /* SETUP_BENCHMARKS_HPC_H */
