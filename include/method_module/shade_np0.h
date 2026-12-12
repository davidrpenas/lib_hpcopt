#ifndef HPCOPT_SHADE_NP0_H
#define HPCOPT_SHADE_NP0_H

/*
 * ============================================================================
 *  HPCOPT_SHADE_NP0 -- EXPERIMENTAL: the initial population of eLSHADE+
 *  (method `shade`), from the environment.   (src/method_module/shade_np0.c)
 * ----------------------------------------------------------------------------
 *  shade.f90 sets its initial population to 18*nvar, the eLSHADE+ rule, and
 *  that is deliberately NOT an input field: not having to tune the population
 *  is part of the algorithm. This variable exists for campaign arms that
 *  measure what another starting population does (100, as the MATLAB runs of
 *  the BioPreDyn B1 paper used), without making the population a setting.
 *
 *    unset          the 18*nvar rule, bit for bit the run it always was;
 *    4..1000000000  that population, for `shade` only (COSHADE keeps its own
 *                   rule; any other method says once that it ignores it);
 *    anything else  refused at setup with ERROR[68], exit code 68.
 *
 *  Read ONCE per process, at setup (setup_benchmark_hpc), never on the way.
 *  When it applies, shade.f90 prints "NP0 = <n> (HPCOPT_SHADE_NP0)" on stdout,
 *  output.c writes the same line into logfile_id0 (printshadenp0_), and the
 *  merged results carry it as the root attribute / run key `shade_np0`.
 * ============================================================================
 */

#include <structure_paralleltestbed.h>

#ifdef __cplusplus
extern "C" {
#endif

#define HPCOPT_SHADE_NP0_MIN 4            /* SHADE_MIN_POPULATION: what LPSR shrinks to */
#define HPCOPT_SHADE_NP0_MAX 1000000000L

/* 1 and *np0 when `text` is a decimal integer in [MIN, MAX] (digits only: no
   sign, no space, no fraction, no exponent); 0 otherwise. */
int  hpcopt_shade_np0_parse(const char *text, int *np0);

/* Setup: reads HPCOPT_SHADE_NP0 for this process. For `shade` an invalid value
   ends the run with ERROR[68]; for another method a set value is reported once
   on rank 0 and ignored. Idempotent (setup runs once per OpenMP copy). */
void hpcopt_shade_np0_refresh(const experiment_total *exp);

/* Fortran (shade.f90), where it sets its population: 1 and *np0 when the
   override is in force, 0 when the 18*nvar rule holds. */
int  hpcopt_shade_np0_(int *np0);

/* The population the last shade run of this process took from the override,
   0 when none did: what the merged results record as `shade_np0`. */
int  hpcopt_shade_np0_applied(void);

#ifdef __cplusplus
}
#endif

#endif /* HPCOPT_SHADE_NP0_H */
