/* Unit test for output_drop_detail_files, the three defects the 2026-08-29
 * re-audit found in it. It is exercised directly because the run directory the
 * library picks cannot be predicted from a job script (it takes the first free
 * name in the <OUT>, <OUT>_1, <OUT>_2 sequence), so decoys cannot be planted in
 * it beforehand -- and the "merge failed" case cannot be triggered from a real
 * run at all.
 *
 *   A. it deleted logfile_idN, which was in neither the HDF5 nor anywhere else
 *   B. it matched by PREFIX, so results_old.h5 and a previous run in the same
 *      directory were collateral
 *   C. it deleted without checking the merge had produced anything
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>

int output_drop_detail_files(const char *rundir, int nproc, int keep_anytime);

static int fails = 0;

static void touch(const char *dir, const char *name, const char *body)
{
    char p[1600];
    snprintf(p, sizeof(p), "%s/%s", dir, name);
    FILE *f = fopen(p, "w");
    if (f) { fputs(body, f); fclose(f); }
}

static int there(const char *dir, const char *name)
{
    char p[1600];
    struct stat st;
    snprintf(p, sizeof(p), "%s/%s", dir, name);
    return stat(p, &st) == 0;
}

static void must_be(const char *dir, const char *name, int want, const char *why)
{
    int got = there(dir, name);
    if (got == want) {
        printf("  ok   %-26s %s\n", name, why);
    } else {
        printf("  FAIL %-26s %s (expected %s, it is %s)\n", name, why,
               want ? "kept" : "deleted", got ? "kept" : "deleted");
        fails++;
    }
}

/* the artifacts a 3-rank run leaves behind */
static void populate(const char *dir)
{
    int i;
    for (i = 0; i < 3; i++) {
        char n[128];
        snprintf(n, sizeof(n), "convergence_id%d.csv", i);   touch(dir, n, "x");
        snprintf(n, sizeof(n), "gantt_id%d.csv", i);         touch(dir, n, "x");
        snprintf(n, sizeof(n), "hyper_gantt_id%d.csv", i);   touch(dir, n, "x");
        snprintf(n, sizeof(n), "percentage_id%d.csv", i);    touch(dir, n, "x");
        snprintf(n, sizeof(n), "logfile_id%d", i);           touch(dir, n, "x");
        snprintf(n, sizeof(n), "anytime_id%d.csv", i);       touch(dir, n, "x");
    }
    touch(dir, "gantt.m", "x");
    /* decoys: a neighbouring run and unrelated files */
    touch(dir, "results_old.h5",       "keep");
    touch(dir, "convergence_id99.csv", "keep");
    touch(dir, "anytime_id99.csv",     "keep");
    touch(dir, "anytime_all_id0.csv",  "keep");
    touch(dir, "result",               "keep");
    touch(dir, "notes.txt",            "keep");
}

int main(void)
{
    /* A DIRECTORY OF ITS OWN UNDER TMPDIR, named on stdout and removed at the
       end. It was the fixed /tmp/hpcopt_droptest, emptied and refilled by every
       run whatever TMPDIR said: each suite run left it on the login node, outside
       its caller's folders (S2, 2026-10-21), and two runs at once would have
       emptied each other's files. */
    const char *tmp = getenv("TMPDIR");
    char dir[4096], cmd[4200];
    int removed;

    if (tmp == NULL || tmp[0] == '\0') tmp = "/tmp";
    snprintf(dir, sizeof dir, "%s/hpcopt_droptest.XXXXXX", tmp);
    if (mkdtemp(dir) == NULL) { perror("test_drop: mkdtemp"); return 1; }
    printf("dir: %s\n", dir);

    /* ---- C. no results.h5: nothing may be touched -------------------- */
    printf("C. merge produced nothing -> delete nothing\n");
    populate(dir);
    removed = output_drop_detail_files(dir, 3, 0);
    if (removed == 0) printf("  ok   returned 0, nothing removed\n");
    else { printf("  FAIL removed %d files with no results.h5\n", removed); fails++; }
    must_be(dir, "convergence_id0.csv", 1, "survives a failed merge");
    must_be(dir, "logfile_id0",         1, "survives a failed merge");
    must_be(dir, "anytime_id0.csv",     1, "the record of a run with no merge stays");

    /* ---- an empty results.h5 is not a merge either ------------------- */
    printf("C2. results.h5 exists but is empty -> delete nothing\n");
    touch(dir, "results.h5", "");
    removed = output_drop_detail_files(dir, 3, 0);
    if (removed == 0) printf("  ok   returned 0\n");
    else { printf("  FAIL removed %d with an empty results.h5\n", removed); fails++; }
    must_be(dir, "convergence_id0.csv", 1, "survives an empty results.h5");

    /* ---- the good case ---------------------------------------------- */
    printf("A+B. a real merge -> own artifacts go, everything else stays\n");
    touch(dir, "results.h5", "not really hdf5 but non-empty");
    removed = output_drop_detail_files(dir, 3, 0);
    printf("  removed %d files\n", removed);

    must_be(dir, "convergence_id0.csv", 0, "embedded as /csv/convergence");
    must_be(dir, "gantt_id2.csv",       0, "embedded as /csv/gantt");
    must_be(dir, "hyper_gantt_id1.csv", 0, "embedded as /csv/hyper_gantt");
    must_be(dir, "percentage_id0.csv",  0, "embedded as /csv/percentage");
    must_be(dir, "logfile_id1",         0, "embedded as /log");
    must_be(dir, "gantt.m",             0, "generated from an embedded csv");
    must_be(dir, "anytime_id0.csv",     0, "stored as /anytime and \"anytime\"");
    must_be(dir, "anytime_id2.csv",     0, "stored as /anytime, rank 2");

    must_be(dir, "results.h5",          1, "the whole point");
    must_be(dir, "results_old.h5",      1, "B: prefix 'result' must not eat it");
    must_be(dir, "convergence_id99.csv",1, "B: rank 99 is not ours");
    must_be(dir, "anytime_id99.csv",    1, "B: rank 99's record is not ours");
    must_be(dir, "anytime_all_id0.csv", 1, "the diagnostic dump is not a detail file");
    must_be(dir, "result",              1, "B: not embedded, must not be deleted");
    must_be(dir, "notes.txt",           1, "B: nothing to do with us");

    /* ---- D. the anytime record is not whole in the merged files ----------
       A row the arrays could not take, or a rank whose part could not be
       written, leaves the merged files without the whole record: its text file
       is then the only copy of the missing rows (main_file.c reduces
       hpcopt_anytime_complete over the ranks and hands the answer here). */
    printf("D. a merge without the whole anytime record -> its text files stay\n");
    populate(dir);
    removed = output_drop_detail_files(dir, 3, 1);
    printf("  removed %d files\n", removed);
    must_be(dir, "convergence_id0.csv", 0, "the rest of the drop is unchanged");
    must_be(dir, "logfile_id1",         0, "the rest of the drop is unchanged");
    must_be(dir, "anytime_id0.csv",     1, "D: the only copy of rows the merged files lack");
    must_be(dir, "anytime_id2.csv",     1, "D: every rank's, as only the run knows which lost a row");

    snprintf(cmd, sizeof cmd, "rm -rf '%s'", dir);
    if (system(cmd) != 0) { printf("  FAIL could not remove %s\n", dir); fails++; }

    printf("\n%d failures\n", fails);
    return fails != 0;
}
