/* validation/test_output_negcost.c -- block 1ny.
 *
 * WHAT THE OUTPUT LAYER DOES WITH A COST THAT IS NEGATIVE, ZERO OR -1. A
 * Gaussian negative log-likelihood whose noise parameters are estimated
 * (PEtab_PL_v4_0_0) is negative at its good points, and a VEP cost (||R||) is
 * exactly 0 at the parameters that made the data; the output code was written
 * for costs that are positive and nowhere near -1.
 *
 *   percentage  matlab_plot_file_porcentage turns percentage.csv into the
 *               MATLAB bar plot. Each of the three values of a row used to
 *               start at -1.0, the "not read" mark, so a row whose BestFx or
 *               Percentage was exactly -1 was dropped, and the values were
 *               tested once more after the end of the file, so the last row
 *               was always written twice. Every row of the CSV must appear in
 *               the .m once, in order, and the header must not; and a CSV
 *               with its header alone must not give a .m that reads a
 *               porcent%d it never set.
 *   lsaudit     improvelocalsolver_'s LS_AUDIT row: rel_improv is
 *               (f_in - f_out) / |f_in|, and with f_in = 0 it was written as 0
 *               whatever f_out was, so a collector counting "improved by more
 *               than x %" missed every search that left a cost of exactly 0
 *               (VEP P1 at its data) -- the denominator is now |f_out| there.
 *   banner      bechmark_message printed <vtr> and the benchmark's default
 *               one with %.10lf: the PEtab library's default, -DBL_MIN, came
 *               out as -0.0000000000 (a default target of 0, which a negative
 *               cost meets at once), and -DBL_MAX or the campaigns' -1e100
 *               as a 100- to 309-digit integer. Both now read back exactly,
 *               in a line of at most 80 characters (%.17g).
 *   scale       (built with -DMPI2: the code is in the MPI half of
 *               matlab_plot_file) the convergence plot's axes were log iff
 *               <vtr> > 0, which says nothing about the data: a run with the
 *               campaigns' <vtr> -1e100 got a linear axis over costs spanning
 *               decades, and a positive <vtr> over negative costs a log axis
 *               MATLAB cannot draw them on. The .m now decides it from the
 *               values it plots, each axis from its own (Y the costs, X the
 *               times), and the same data give the same text whatever <vtr>
 *               is.
 *
 * The REAL entry points are driven through a hand-built experiment_total, as
 * test_printsolution.c drives printsolution_: src/output/output.c is linked
 * with --unresolved-symbols=ignore-all, because the unit reaches HDF5, JSON,
 * the benchmarks and MPI, none of which these entry points call.
 *
 *   test_output_negcost DIR      (DIR: an empty directory the test writes in)
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <float.h>
#include <unistd.h>
#include <structure_paralleltestbed.h>

void matlab_plot_file_porcentage(experiment_total exp1, int end, char *stringpath, int idppar);
void improvelocalsolver_(void *exp1_, double *fval, double *fvalold);

static int checks = 0, failures = 0;
#define CHECK(cond, ...)                                                      \
    do {                                                                      \
        checks++;                                                             \
        printf("%s", (cond) ? "ok  : " : "FAIL: ");                          \
        printf(__VA_ARGS__);                                                  \
        printf("\n");                                                         \
        if (!(cond)) failures++;                                              \
    } while (0)

static char *slurp(const char *path)
{
    FILE *f = fopen(path, "r");
    long n;
    char *s;
    if (f == NULL) return NULL;
    fseek(f, 0, SEEK_END);
    n = ftell(f);
    fseek(f, 0, SEEK_SET);
    s = (char *) calloc((size_t) n + 1, 1);
    if (s != NULL && fread(s, 1, (size_t) n, f) != (size_t) n) { free(s); s = NULL; }
    fclose(f);
    return s;
}

static void write_file(const char *path, const char *text)
{
    FILE *f = fopen(path, "w");
    if (f == NULL) { perror(path); exit(2); }
    fputs(text, f);
    fclose(f);
}

/* ---- percentage: matlab_plot_file_porcentage ---------------------------- */
static void case_percentage(const char *dir, const char *tag, const char *csv_text,
                            const char *want_rows)
{
    char csv[1024], mfile[1024];
    experiment_total exp;
    char *m;

    memset(&exp, 0, sizeof exp);
    snprintf(csv, sizeof csv, "%s/%s_percentage.csv", dir, tag);
    snprintf(mfile, sizeof mfile, "%s/%s_percentage.m", dir, tag);
    remove(mfile);
    write_file(csv, csv_text);
    exp.test.log_percentage = csv;     /* the .m is this path minus ".csv", plus ".m" */
    matlab_plot_file_porcentage(exp, 1, csv, 0);
    m = slurp(mfile);
    CHECK(m != NULL, "%s: matlab_plot_file_porcentage wrote %s", tag, mfile);
    if (m == NULL) return;
    CHECK(strncmp(m, want_rows, strlen(want_rows)) == 0,
          "%s: every row of the CSV once, in order, and nothing else before ' ];'\n"
          "      want: %s\n      got:  %.*s", tag, want_rows, (int) strlen(want_rows) + 40, m);
    free(m);
}

/* A percentage.csv with its header alone (a rank that never migrated): the .m
   used to get " ];" with no "porcent0 = [" before it, and every line after it
   read a porcent0 nobody had set. Nothing may refer to it now. */
static void case_percentage_empty(const char *dir)
{
    char csv[1024], mfile[1024];
    experiment_total exp;
    char *m;

    memset(&exp, 0, sizeof exp);
    snprintf(csv, sizeof csv, "%s/empty_percentage.csv", dir);
    snprintf(mfile, sizeof mfile, "%s/empty_percentage.m", dir);
    remove(mfile);
    write_file(csv, "Time,BestFx,Percentage\n");
    exp.test.log_percentage = csv;
    matlab_plot_file_porcentage(exp, 1, csv, 0);
    m = slurp(mfile);
    CHECK(m != NULL, "empty: matlab_plot_file_porcentage wrote %s", mfile);
    if (m == NULL) return;
    CHECK(strstr(m, "porcent0(") == NULL && strstr(m, "bar(") == NULL && strstr(m, "];") == NULL,
          "empty: a CSV with no row gives a .m that reads no undefined porcent0 and plots nothing\n"
          "      got: %.300s", m);
    CHECK(m[0] == '%', "empty: and says why, in a MATLAB comment (got: %.80s)", m);
    free(m);
}

/* ---- lsaudit: improvelocalsolver_'s LS_AUDIT row ------------------------ */
/* output.c's `ran` column; the guard is not part of this test. */
int ls_budget_search_ran(void) { return 1; }

static void case_lsaudit(const char *dir)
{
    static const struct { double fi, fo, rel; const char *what; } rows[] = {
        { 4.0,     3.0,    0.25,  "a positive cost, as before: (fi - fo) / |fi|" },
        { -2.0,    -3.0,   0.5,   "a negative cost: (fi - fo) / |fi|, an improvement is positive" },
        { 0.0,     -0.5,   1.0,   "f_in = 0 and an improvement: (fi - fo) / |fo| = 1, not 0" },
        { 0.0,     2.0,    -1.0,  "f_in = 0 and a worse point: -1, not 0" },
        { 0.0,     0.0,    0.0,   "f_in = f_out = 0: 0" },
    };
    const int n = (int) (sizeof rows / sizeof rows[0]);
    char prefix[1024], csv[1100], line[512];
    experiment_total exp;
    experiment_method_ScatterSearch method;
    local_options lopt;
    local_solver ls;
    FILE *f;
    int k, got = 0;

    memset(&exp, 0, sizeof exp);
    memset(&method, 0, sizeof method);
    memset(&lopt, 0, sizeof lopt);
    memset(&ls, 0, sizeof ls);
    lopt.solver = (char *) "nl2sol.dn2gb";
    method.loptions = &lopt;
    exp.methodScatterSearch = &method;
    exp.ls = &ls;
    exp.test.bench.type = "pythonNLP";
    exp.execution.idp = 0;
    snprintf(prefix, sizeof prefix, "%s/lsaudit", dir);
    snprintf(csv, sizeof csv, "%s.rank0.csv", prefix);
    remove(csv);
    setenv("LS_AUDIT", prefix, 1);
    for (k = 0; k < n; k++) {
        double fi = rows[k].fi, fo = rows[k].fo;
        improvelocalsolver_(&exp, &fo, &fi);
    }
    unsetenv("LS_AUDIT");

    f = fopen(csv, "r");
    CHECK(f != NULL, "lsaudit: LS_AUDIT wrote %s", csv);
    if (f == NULL) return;
    if (fgets(line, sizeof line, f) == NULL) line[0] = '\0';
    CHECK(strncmp(line, "bench,current_bench,solver,f_in,f_out,improved,rel_improv,ran", 61) == 0,
          "lsaudit: the header line");
    while (fgets(line, sizeof line, f) != NULL && got < n) {
        double fi, fo, rel;
        int improved;
        /* bench,current_bench,solver,f_in,f_out,improved,rel_improv,ran */
        const char *p = line;
        int field;
        for (field = 0; field < 3 && p != NULL; field++) { p = strchr(p, ','); if (p) p++; }
        if (p == NULL || sscanf(p, "%lf,%lf,%d,%lf", &fi, &fo, &improved, &rel) != 4) break;
        CHECK(fi == rows[got].fi && fo == rows[got].fo && rel == rows[got].rel,
              "lsaudit: %s (f_in %g, f_out %g: rel_improv %g, want %g)",
              rows[got].what, fi, fo, rel, rows[got].rel);
        got++;
    }
    fclose(f);
    CHECK(got == n, "lsaudit: %d rows read back, %d written", got, n);
}

/* ---- banner: bechmark_message's two Value To Reach lines ---------------- */
void bechmark_message(experiment_total *exp, const char *name);

/* The value printed after `label` in `text`, and the length of that line. */
static int banner_value(const char *text, const char *label, double *v, size_t *len)
{
    const char *p = strstr(text, label), *e;
    char *end = NULL;
    if (p == NULL) return 0;
    e = strchr(p, '\n');
    *len = e ? (size_t) (e - p) : strlen(p);
    p += strlen(label);
    *v = strtod(p, &end);
    return end != p;
}

static void case_banner(const char *dir, double vtr, double vtr_default, const char *what)
{
    char path[1024];
    experiment_total exp;
    FILE *f;
    int saved;
    char *text;
    double v = 0.0, vd = 0.0;
    size_t len = 0, lend = 0;
    int got_v, got_d;

    memset(&exp, 0, sizeof exp);
    exp.test.bench.type = "systemBiology_PETAB";
    exp.test.bench.dim = 294;
    exp.test.VTR = vtr;
    exp.test.VTR_default = vtr_default;
    snprintf(path, sizeof path, "%s/banner.txt", dir);
    fflush(stdout);
    saved = dup(1);
    f = fopen(path, "w");
    if (f == NULL || saved < 0) { perror(path); exit(2); }
    dup2(fileno(f), 1);
    bechmark_message(&exp, "PEtab_PL_v4_0_0");
    fflush(stdout);
    dup2(saved, 1);
    close(saved);
    fclose(f);
    text = slurp(path);
    if (text == NULL) { CHECK(0, "banner: %s: nothing written", what); return; }
    got_v = banner_value(text, "    Value To Reach           : ", &v, &len);
    got_d = banner_value(text, "    [DEFAULT] Value To Reach : ", &vd, &lend);
    CHECK(got_v && v == vtr && len <= 80,
          "banner: %s: 'Value To Reach' reads back as %.17g, in a line of %zu characters (want %.17g, <= 80)",
          what, v, len, vtr);
    CHECK(got_d && vd == vtr_default && lend <= 80,
          "banner: %s: '[DEFAULT] Value To Reach' reads back as %.17g, in a line of %zu characters "
          "(want %.17g, <= 80)", what, vd, lend, vtr_default);
    free(text);
}

#ifdef MPI2
/* ---- scale: matlab_plot_file's convergence plot (MPI builds only) ------- */
void matlab_plot_file(experiment_total exp1, char *string, char *string2, const char *color,
                      int ancho_linea, const char *marca, int par, int idp, int NPROC, int func,
                      int end, int initp);

/* The .m matlab_plot_file writes for one rank's convergence CSV, as the MPI
   end-of-run code calls it for the last rank (par 1, end 1). */
static char *plot_text(const char *dir, const char *tag, double vtr, const char *csv_text)
{
    char csv[1024], base[1024], mfile[1024];
    experiment_total exp;
    char color = 'k', marca = 'o';

    memset(&exp, 0, sizeof exp);
    exp.test.VTR = vtr;
    snprintf(csv, sizeof csv, "%s/%s_conv.csv", dir, tag);
    snprintf(base, sizeof base, "%s/%s_plot.csv", dir, tag);   /* the .m is this minus ".csv", plus ".m" */
    snprintf(mfile, sizeof mfile, "%s/%s_plot.m", dir, tag);
    remove(mfile);
    write_file(csv, csv_text);
    matlab_plot_file(exp, base, csv, &color, 2, &marca, 1, 0, 1, 1, 1, 1);
    return slurp(mfile);
}

/* From the first line that sets the axes' scale (or decides it) to the end. */
static const char *scale_part(const char *m)
{
    const char *a = strstr(m, "plotted_fx"), *b = strstr(m, "set(gca");
    if (a == NULL) return b;
    return (b == NULL || a < b) ? a : b;
}

static void case_scale(const char *dir)
{
    static const char *pos = "Time,BestFx,N_evals,N_Call_Local_solver,N_Migration\n"
                             "0.5,250.0,10,0,0\n1.5,3.5,40,0,0\n4.0,0.0025,90,1,0\n";
    static const char *neg = "Time,BestFx,N_evals,N_Call_Local_solver,N_Migration\n"
                             "0.5,250.0,10,0,0\n1.5,-3.5,40,0,0\n4.0,-8578.5,90,1,0\n";
    char *p_hi = plot_text(dir, "pos_vtr_hi", 1e-8, pos);
    char *p_lo = plot_text(dir, "pos_vtr_lo", -1e100, pos);
    char *n_hi = plot_text(dir, "neg_vtr_hi", 1e-8, neg);
    static const char *want = "plotted_fx = [ linebest(:); p1_1(:) ];\n"
                              "plotted_t = [ timeline(:); x1_1(:) ];\n"
                              "set(gca,'FontSize',12,'TickDir','out','Box','On','LineWidth',2.0);\n"
                              "if (all(plotted_fx > 0))\nset(gca, 'YScale', 'log');\nend\n"
                              "if (all(plotted_t > 0))\nset(gca, 'XScale', 'log');\nend\n";
    const char *s;

    CHECK(p_hi && p_lo && n_hi, "scale: matlab_plot_file wrote the three .m files");
    if (!(p_hi && p_lo && n_hi)) return;
    CHECK(scale_part(p_hi) && scale_part(p_lo) && strcmp(scale_part(p_hi), scale_part(p_lo)) == 0,
          "scale: the scale the plot gets does not depend on <vtr> (1e-8 and -1e100, the same data: "
          "the same text)");
    s = scale_part(n_hi);
    CHECK(s != NULL && strncmp(s, want, strlen(want)) == 0,
          "scale: it is decided by the data, each axis by its own values: Y log only if every plotted cost "
          "(the best line and each rank's curve) is > 0, X log only if every plotted time is\n"
          "      got: %.400s", s ? s : "(none)");
    CHECK(s != NULL && strstr(s, "'YScale', 'log','XScale'") == NULL,
          "scale: the costs no longer decide the X axis (the two scales are not set together)");
    free(p_hi); free(p_lo); free(n_hi);
}
#endif

int main(int argc, char **argv)
{
    const char *dir = (argc > 1) ? argv[1] : ".";

#ifdef MPI2
    case_scale(dir);
    printf("%s: test_output_negcost (MPI2 build): %d checks, %d failed\n", failures ? "FAIL" : "ok  ",
           checks, failures);
    return failures ? 1 : 0;
#endif
    case_lsaudit(dir);
    /* What lib_cell_cycle_petab_bench.so exported until 2026-10-23 for every
       PEtab variant: -DBL_MIN, printed as -0.0000000000. */
    case_banner(dir, 1e-8, -DBL_MIN, "the deployed PEtab default -DBL_MIN");
    /* What it exports from 2026-10-23 on, under the campaigns' <vtr>. */
    case_banner(dir, -1e100, -DBL_MAX, "-1e100 and the new PEtab default -DBL_MAX");

    /* A cost of exactly -1 and a percentage of exactly -1 are rows like any
       other; the last row is written once. */
    case_percentage(dir, "minus_one",
                    "Time,BestFx,Percentage\n"
                    "0.5,10.0,1.0\n"
                    "1.0,-1.0,50.0\n"
                    "2.0,-3.25,-1.0\n"
                    "3.0,-8578.5,12.5\n",
                    "porcent0 = [ 0.500000 10.000000 1.000000 ;"
                    "\n 1.000000  -1.000000  50.000000;"
                    "\n 2.000000  -3.250000  -1.000000;"
                    "\n 3.000000  -8578.500000  12.500000; ];");
    /* Positive costs, as every run before PEtab v4 had: the last row was the
       one written twice. */
    case_percentage(dir, "positive",
                    "Time,BestFx,Percentage\n"
                    "0.25,7.5,0.5\n"
                    "0.75,2.5,66.666666\n",
                    "porcent0 = [ 0.250000 7.500000 0.500000 ;"
                    "\n 0.750000  2.500000  66.666666; ];");
    case_percentage_empty(dir);

    printf("%s: test_output_negcost: %d checks, %d failed\n", failures ? "FAIL" : "ok  ", checks, failures);
    return failures ? 1 : 0;
}
