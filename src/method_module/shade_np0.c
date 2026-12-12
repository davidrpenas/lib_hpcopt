/*
 * HPCOPT_SHADE_NP0 -- EXPERIMENTAL override of eLSHADE+'s initial population.
 * See include/method_module/shade_np0.h for the contract and
 * internal note 2026-10-20-anytime-trace-design for
 * the reasons.
 *
 * WHY AN ENVIRONMENT VARIABLE AND NOT AN INPUT FIELD. The population of
 * eLSHADE+ is deliberately not a setting: not having to tune it is a property of
 * the algorithm (18*nvar, with linear population size reduction down to 4).
 * The campaign of 2026-10-20 still wants arms that start from 100 individuals
 * -- the size the MATLAB eLSHADE+ runs of the BioPreDyn B1 paper used, and the
 * one 18*nvar = 31662 cannot finish a generation of in 3 hours -- so the
 * override lives outside the input, is said on stdout and in the logfile, and
 * is recorded in the merged results, where a run's population can be read
 * back.
 *
 * READ ONCE, AT SETUP. getenv walks environ, and a value that changed between
 * setup and the method would give two populations in one process. An invalid
 * value is refused there, before any evaluation: a typo in a campaign script
 * must not silently run the 18*nvar arm under the wrong label.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef MPI2
#include <mpi.h>
#endif

#include <structure_paralleltestbed.h>
#include <def_errors.h>
#include "shade_np0.h"

static int s_set     = 0;   /* a valid override is in force for this process */
static int s_value   = 0;
static int s_applied = 0;   /* the population shade took from it, 0 when none */

int hpcopt_shade_np0_parse(const char *text, int *np0)
{
    const char *p;
    long v = 0;

    if (text == NULL || *text == '\0') return 0;
    for (p = text; *p != '\0'; p++) {
        if (*p < '0' || *p > '9') return 0;           /* sign, space, '.', 'e', ... */
        v = 10 * v + (*p - '0');
        if (v > HPCOPT_SHADE_NP0_MAX) return 0;      /* before it can overflow */
    }
    if (v < HPCOPT_SHADE_NP0_MIN) return 0;
    if (np0 != NULL) *np0 = (int) v;
    return 1;
}

static int is_shade(const experiment_total *exp)
{
    return exp != NULL && exp->methodScatterSearch != NULL
        && exp->methodScatterSearch->eSSversion != NULL
        && strcmp(exp->methodScatterSearch->eSSversion, "shade") == 0;
}

void hpcopt_shade_np0_refresh(const experiment_total *exp)
{
    const char *v = getenv("HPCOPT_SHADE_NP0");

    s_set = 0;
    s_value = 0;
    if (v == NULL) return;

    if (!is_shade(exp)) {
        /* Not refused: the variable does nothing here, and a campaign script
           that exports it for its shade arms may well run other methods in
           the same environment. Said once, so nobody believes it applied. */
        static int warned = 0;
        if (!warned && exp != NULL && exp->execution.idp == 0) {
            warned = 1;
            printf("WARNING: HPCOPT_SHADE_NP0 is set (\"%.40s\") and ignored: it applies to the "
                   "method shade only (this run: %s)\n", v,
                   (exp->methodScatterSearch != NULL && exp->methodScatterSearch->eSSversion != NULL)
                       ? exp->methodScatterSearch->eSSversion : "unknown");
            fflush(stdout);
        }
        return;
    }

    if (!hpcopt_shade_np0_parse(v, &s_value)) {
        fprintf(stderr, "%s\n*\tHPCOPT_SHADE_NP0=\"%.40s\": the initial population of shade must be a "
                        "decimal integer from %d to %ld.\n", error68, v, HPCOPT_SHADE_NP0_MIN,
                        HPCOPT_SHADE_NP0_MAX);
        fflush(stderr);
#ifdef MPI2
        {
            int up = 0;
            MPI_Initialized(&up);
            if (up) MPI_Abort(MPI_COMM_WORLD, 68);
        }
#endif
        exit(68);
    }
    s_set = 1;
}

int hpcopt_shade_np0_(int *np0)
{
    if (!s_set || np0 == NULL) return 0;
    *np0 = s_value;
    s_applied = s_value;
    return 1;
}

int hpcopt_shade_np0_applied(void) { return s_applied; }
