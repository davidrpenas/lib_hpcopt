/* Writes ONE per-rank JSON part through the real src/output/output_json.c and
 * leaves it on disk for the suite block to parse with Python.
 *
 * What it pins down, and why each one was worth pinning:
 *
 *   * THE CURVE IS THE IMPROVING POINTS, NOT EVERY POINT. savehdf5point_ is
 *     reached from two callers with different halves of the same point, and the
 *     middle call below is a WORSE value: it must leave the curve alone and it
 *     must not overwrite the best vector either. Two rows out of three calls is
 *     the whole contract of jsonout_record_point in one assertion.
 *   * DBL_MAX AND NaN ARE null. DBL_MAX is how this library spells "no value"
 *     (VTR when the input gives none); JSON can spell neither it nor NaN, and a
 *     naive %.17g writes 1.7976931348623157e+308 and nan, the second of which
 *     is not JSON at all and makes the whole file unparseable.
 *   * THE COUNTING COLUMNS ARE INTEGERS. The CSVs are read as doubles, so
 *     N_evals would otherwise come out as 100.0 -- a float where the run has an
 *     integer, in a file whose entire purpose is to be read by something else.
 *   * THE LOG SURVIVES ESCAPING. It is free-form text written by the run: it
 *     contains quotes, backslashes, newlines, tabs, control bytes and UTF-8,
 *     and every one of them has to come back out of json.load byte-identical.
 *
 * It uses jsonout_end_for_test rather than jsonout_end so that no
 * experiment_total, no MPI rank and no benchmark is needed; the two share the
 * same writer, so the layout under test is the shipped layout.
 *
 *   gcc -O0 -o t test_output_json_part.c ../src/output/output_json.c \
 *       ../src/output/csv_table.c -I../include -I../include/method_module \
 *       -I../include/method_module/eSS -I../include/input \
 *       -I../include/structure_data -I../include/output -I../include/error \
 *       -I../include/method_module_fortran -I../benchmarks/bbob \
 *       -I../benchmarks/systemsBiology -I../benchmarks/customized -lm
 *   ./t <dir>            # writes <dir>/part_id1.json, prints its path
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <float.h>
#include <math.h>

#include <structure_paralleltestbed.h>
#include <output_json.h>
#include <anytime.h>

/* The anytime record's rows are timed by this clock, so the part can be held
   to exact numbers. */
static double g_now = 0.0;
static double fake_now(void) { return g_now; }

/* The log is deliberately nasty: a quote, a backslash, a newline, a tab, a
 * control byte and two-and-three-byte UTF-8 written as explicit octets so that
 * this file's own encoding cannot change what is tested. */
static const char LOGTEXT[] =
    "run said \"hi\" and used a \\ backslash\n"
    "\ttabbed line, control byte \x01 here\n"
    "utf-8: \xc3\xb1 \xe2\x82\xac\n";

static int write_file(const char *path, const char *text)
{
    FILE *f = fopen(path, "wb");
    if (f == NULL) { fprintf(stderr, "FAIL: cannot write %s\n", path); return 0; }
    fputs(text, f);
    if (ferror(f)) { fclose(f); fprintf(stderr, "FAIL: short write on %s\n", path); return 0; }
    if (fclose(f) != 0) { fprintf(stderr, "FAIL: cannot close %s\n", path); return 0; }
    return 1;
}

int main(int argc, char **argv)
{
    const char *dir = (argc > 1) ? argv[1] : ".";
    char conv[1200], logp[1200], part[1200];
    jsonout_meta m;
    double x1[3] = { 1.0,  2.0,  3.0 };
    double x2[3] = { 9.0,  9.0,  9.0 };
    double x3[3] = { 4.5, -5.5,  6.5 };

    snprintf(conv, sizeof(conv), "%s/convergence_id1.csv", dir);
    snprintf(logp, sizeof(logp), "%s/logfile_id1", dir);
    snprintf(part, sizeof(part), "%s/part_id1.json", dir);

    if (!write_file(conv,
            "Time,BestFx,N_evals,N_Call_Local_solver,N_Migration\n"
            "0.5,10,100,1,0\n"
            "1.5,5,300,2,1\n"))
        return 1;
    if (!write_file(logp, LOGTEXT)) return 1;

    remove(part);

    jsonout_configure(1);
    jsonout_set_rundir(dir);

    /* improvement -> row 1, best vector {1,2,3} */
    jsonout_record_point(10.0, 1.0, 100L, x1, 3);
    /* WORSE -> no row, and the vector must NOT be taken */
    jsonout_record_point(20.0, 2.0, 200L, x2, 3);
    /* improvement -> row 2, best vector {4.5,-5.5,6.5} */
    jsonout_record_point( 5.0, 3.0, 300L, x3, 3);

    memset(&m, 0, sizeof(m));
    m.benchmark_type  = "unit\"test";       /* the escaper has to survive it   */
    m.dim             = 3;
    m.VTR             = DBL_MAX;            /* "no value" -> null              */
    m.VTR_default     = -1.0e10;
    m.max_eval        = 1.0e6;
    m.maxtime         = (double) NAN;       /* NaN -> null                     */
    m.n_run           = 1;
    m.csv_convergence = conv;
    m.csv_gantt       = NULL;               /* absent -> {}                    */
    m.csv_hyper_gantt = NULL;
    m.csv_percentage  = NULL;
    m.logfile         = logp;

    /* THE ANYTIME RECORD rides along in every part: two rows here (7, then
       3.5; the 9 in between is worse), timed from initTIME = 0. test.output 0:
       the record keeps its rows in memory and writes no text file. */
    {
        static experiment_total e;
        memset(&e, 0, sizeof(e));
        e.execution.compute_costfunction = 1;
        e.execution.idp = 1;
        hpcopt_anytime_set_clock(fake_now);
        hpcopt_anytime_begin_run(&e, dir);
        g_now = 0.25; hpcopt_anytime_eval(&e, &e, 7.0, ANYTIME_SITE_GLOBAL);
        g_now = 0.5;  hpcopt_anytime_eval(&e, &e, 9.0, ANYTIME_SITE_GLOBAL);
        g_now = 1.0;  hpcopt_anytime_eval(&e, &e, 3.5, ANYTIME_SITE_GLOBAL);
        hpcopt_anytime_end_run();
    }

    jsonout_end_for_test(1, &m);

    /* And a second part, rank 2, from a run whose record is off (a problem with
       nonlinear constraints): "anytime" is null there, next to part_id1.json. */
    {
        static experiment_total e2;
        memset(&e2, 0, sizeof(e2));
        e2.test.ineq = 1;
        hpcopt_anytime_begin_run(&e2, dir);
        jsonout_set_rundir(dir);
        jsonout_end_for_test(2, &m);
    }

    {
        FILE *f = fopen(part, "rb");
        if (f == NULL) { fprintf(stderr, "FAIL: %s was not written\n", part); return 1; }
        fclose(f);
    }
    printf("%s\n", part);
    return 0;
}
