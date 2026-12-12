#ifndef LS_GN_H
#define LS_GN_H
/* Which function a problem class actually minimises, and therefore how the
   Gauss-Newton Hessian built from its Jacobian has to be scaled - see ls_gn.c.
   The numeric values match the #defines this replaced in localsolvers.c. */
enum gn_convention {
    GN_SSQ      = 0,  /* f = sum(r^2)             -> hess = 2*J^T*J             */
    GN_HALF_SSQ = 1,  /* f = 0.5*sum(r^2) + const -> hess = J^T*J               */
    GN_NORM     = 2,  /* f = ||R||                -> hess = (J^TJ-gg^T)/||R||   */
    GN_NONE     = 3   /* no residual decomposition: Gauss-Newton does not apply */
};

/* The convention declared for `typebench` (exp->test.bench.type). A class that
   is not in the table returns GN_NONE, and so does a NULL. */
int ls_gn_convention(const char *typebench);

/* The alpha to hand dsyrk for that convention. */
double ls_gn_alpha(int convention);

/* A short name for the log line, one per convention. */
const char *ls_gn_convention_name(int convention);

/* THE RUN-TIME CHECK THAT THE COST FOLLOWS ITS CLASS'S CONVENTION, from samples
   (cost f, sum of squares of the residuals ssq) of one point each, taken by
   localsolvers.c in two places: ls_check_residual_convention at the start point
   of a residual-solver search (the cost asked for alone, then the residuals:
   the only way to see an AMIGO model on llk), and calcr_ at nl2sol's own
   evaluations where the residual-mode value IS the cost (HALF_SSQ, NORM: no
   extra evaluation; those can break the convention but never close the
   verdict, see ls_gn_offset_probe). SSQ and NORM: f must be ssq, or sqrt(ssq), within 5 % at
   every sample (an AMIGO model on llk breaks it). HALF_SSQ: f - 0.5*ssq must be
   the same constant at every sample, within 1e-8 of the largest |f| or 0.5*ssq
   seen (a PEtab problem that estimates its noise parameters breaks it: the cost
   carries 0.5*sum(log(2*pi*sigma^2)) and the residuals do not). Once broken,
   the residual solvers minimise a different function from the cost, and
   ls_gn_offset_broken() says so for the rest of the process. */
#define LS_GN_OFFSET_SAMPLES 3
/* The start-point check spends two evaluations the method does not count on
   each try, whether or not the try gives a sample (no residuals at that point,
   a cost that is not finite, the first sample's point again); this many tries
   per process at most, so it costs at most 4 x LS_GN_OFFSET_SAMPLES of them. */
#define LS_GN_OFFSET_TRIES (2 * LS_GN_OFFSET_SAMPLES)
enum { LS_GN_OFFSET_OK = 0, LS_GN_OFFSET_BROKEN = 1 };

/* 1 while a sample can still change the verdict: not broken, and fewer than
   LS_GN_OFFSET_SAMPLES samples taken. */
int ls_gn_offset_needed(void);

/* 1, and the try counted, while the start-point check may still spend its two
   evaluations: a sample is needed and fewer than LS_GN_OFFSET_TRIES tries were
   made; 0 otherwise. */
int ls_gn_offset_try(void);

/* Takes one sample. Returns LS_GN_OFFSET_BROKEN the one time the convention is
   found broken, with what was compared in *ref and *got (SSQ/NORM: the value the
   convention expects and the cost; HALF_SSQ: the first sample's offset and this
   one's), LS_GN_OFFSET_OK otherwise. A sample with a cost or a sum of squares
   that is not finite, or (HALF_SSQ) the same two values as the first sample, is
   not counted. */
int ls_gn_offset_sample(int convention, double f, double ssq, double *ref, double *got);

/* The same comparison for a sample of nl2sol's own evaluations (calcr_): it can
   break the convention (and sets the HALF_SSQ reference if none is set yet) but
   is never counted towards the LS_GN_OFFSET_SAMPLES that close the verdict --
   the points of one search are too close to tell a constant offset from a term
   of x (ls_gn.c). */
int ls_gn_offset_probe(int convention, double f, double ssq, double *ref, double *got);

/* The warning, once, on stderr, for what ls_gn_offset_sample returned BROKEN
   with: the class, the bench type, the two values and where the sample came
   from (the start point of a search, an nl2sol evaluation). */
void ls_gn_offset_warn(int convention, const char *typebench, double ref, double got, const char *where);

/* 1 once a sample has broken the convention. */
int ls_gn_offset_broken(void);

/* Back to no sample and no try (tests). */
void ls_gn_offset_reset(void);
#endif
