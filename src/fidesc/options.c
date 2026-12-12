/* fidesc options (P1a Task 4): DEFAULT_OPTIONS, the option / enum / exit-flag name
 * tables and fides' option validation, translated from fides 0.8.2 (d6bb20b):
 * - constants.py:15-82    Options, SubSpaceDim, StepBackStrategy, DEFAULT_OPTIONS;
 * - constants.py:85-100   ExitFlag names;
 * - constants.py:103-208  validate_options, _is_integral, OPTION_RANGES;
 * - minimize.py:332-339   the scg + refine check of Optimizer.__init__.
 *
 * Domain: every numeric option is a C double. fides accepts any numbers.Real and keeps
 * the raw object (Appendix C item 19). The C domain is a Python float, a bool, or a
 * Python int in [-2**63, 2**64) (the harness passes floats and ints, Appendix C item 12):
 * float() of it is the double stored here. Inside it, every comparison of
 * constants.py:161-167 and :177 against 0, 1 and inf answers the same on float(v), and
 * the run header writes float(v) (tracer.py:188). A Python int outside it is not: there
 * np.isnan (constants.py:162) builds an object array and raises TypeError, which C cannot
 * see after float().
 *
 * That is the domain of the validation (the error class of fides_create) and of the run
 * header, not of the arithmetic: fides computes with the raw object. An int that meets a
 * float64 operand is converted first and gives the bits of the stored double (trace-v1
 * §5.1); two ints are multiplied exactly. So a Python int delta_init is reproduced only
 * in part: self.delta stays an int (minimize.py:341; :740 gamma2 * delta keeps it one while
 * gamma2 is an int, the default 2 included) until the first decrease (:709, :744: np.nanmin
 * returns an np.float64), and delta * delta (subproblem.py:79 and :358; steps.py:273 has
 * the same expression) is exact integer arithmetic, rounded once, where C squares the
 * rounded double. The two agree while the radius is exactly a double (every int up to
 * 2**53) and below 2**512; nothing is guaranteed otherwise. For an int that is not a
 * double the two squares can be the same double (2**60 + 1) or one or two ulps apart
 * (2**53 + 1: one ulp, hence other last bits or the other boundary root), and from
 * 2**512 - 2**458 on C has inf where fides still has the largest double. As soon as the
 * exact square rounds to 2**1024 (delta * delta >= 2**1024 - 2**970) fides raises
 * OverflowError (int too large to convert to float, subproblem.py:79), a class without a
 * fidesc status, where the C twin returns FIDES_OK: from 2**512 on, and for ints that are
 * not doubles already from a little under 2**512 - 2**457 on ((2**64 - 1)**8 is one). */
#include <math.h>
#include <stddef.h>
#include <string.h>

#include "fidesc.h"
#include "fidesc_internal.h"

#define COUNT(a) (sizeof(a) / sizeof((a)[0]))

/* DEFAULT_OPTIONS (constants.py:65-82). The run header writes float(value)
 * (tracer.py:186-188, trace-v1 §5.1): the Python ints 0, 0 and 2 become +0.0, +0.0
 * and 2.0, and 1 / 4 is a true division, 0.25 exactly. */
void fides_options_default(fides_options *o)
{
    o->maxiter = 1e3;                                /* :66 */
    o->maxtime = INFINITY;                           /* :67 np.inf */
    o->fatol = 1e-8;                                 /* :68 */
    o->frtol = 1e-8;                                 /* :69 */
    o->xtol = 0.0;                                   /* :70 int 0 */
    o->gatol = 1e-6;                                 /* :71 */
    o->grtol = 0.0;                                  /* :72 int 0 */
    o->subspace_solver = FIDES_SUBSPACE_2D;          /* :73 SubSpaceDim.TWO */
    o->stepback_strategy = FIDES_STEPBACK_REFLECT;   /* :74 StepBackStrategy.REFLECT */
    o->theta_max = 0.95;                             /* :75 */
    o->delta_init = 1.0;                             /* :76 */
    o->mu = 0.25;                                    /* :77 */
    o->eta = 0.75;                                   /* :78 */
    o->gamma1 = 1.0 / 4.0;                           /* :79 1 / 4 */
    o->gamma2 = 2.0;                                 /* :80 int 2 */
    o->history_file = NULL;                          /* :81 None */
}

/* ---- name tables -------------------------------------------------------- */

static const char *const subspace_names[] = {   /* SubSpaceDim values, constants.py:46-48 */
    "2D", "full", "scg"
};

static const char *const stepback_names[] = {   /* StepBackStrategy values, constants.py:57-62 */
    "reflect_single", "reflect", "truncate", "mixed", "refine"
};

/* Enum(name) looks the value up by equality (str enums): an exact, case-sensitive match. */
static int enum_from_name(const char *const *names, int count, const char *name, int *value)
{
    int i;

    if (name == NULL)
        return FIDES_ERR_VALUE;
    for (i = 0; i < count; i++)
        if (strcmp(names[i], name) == 0) {
            *value = i;
            return FIDES_OK;
        }
    return FIDES_ERR_VALUE;
}

int fx_subspace_from_name(const char *name, int *value)
{
    return enum_from_name(subspace_names, (int) COUNT(subspace_names), name, value);
}

int fx_stepback_from_name(const char *name, int *value)
{
    return enum_from_name(stepback_names, (int) COUNT(stepback_names), name, value);
}

const char *fx_subspace_name(int value)
{
    return value >= 0 && value < (int) COUNT(subspace_names) ? subspace_names[value] : NULL;
}

const char *fx_stepback_name(int value)
{
    return value >= 0 && value < (int) COUNT(stepback_names) ? stepback_names[value] : NULL;
}

const char *fx_exitflag_name(int flag)
{
    switch (flag) {                       /* ExitFlag member names, constants.py:92-100 */
    case FIDES_EXIT_DID_NOT_RUN: return "DID_NOT_RUN";
    case FIDES_EXIT_MAXITER: return "MAXITER";
    case FIDES_EXIT_MAXTIME: return "MAXTIME";
    case FIDES_EXIT_NOT_FINITE: return "NOT_FINITE";
    case FIDES_EXIT_EXCEEDED_BOUNDARY: return "EXCEEDED_BOUNDARY";
    case FIDES_EXIT_DELTA_TOO_SMALL: return "DELTA_TOO_SMALL";
    case FIDES_EXIT_FTOL: return "FTOL";
    case FIDES_EXIT_XTOL: return "XTOL";
    case FIDES_EXIT_GTOL: return "GTOL";
    default: return NULL;
    }
}

/* ---- the option table ---------------------------------------------------- */

/* expected_types of validate_options (constants.py:105-122), as the C member holds them */
enum {
    K_INTEGRAL,   /* Integral (maxiter): a double that must pass _is_integral */
    K_REAL,       /* Real: any double */
    K_SUBSPACE,   /* (SubSpaceDim, str): an int that must name a SubSpaceDim member */
    K_STEPBACK,   /* (StepBackStrategy, str): likewise for StepBackStrategy */
    K_PATH        /* (str, os.PathLike, NoneType): history_file */
};

typedef struct opt_def {
    const char *name;   /* Options value (constants.py:21-36) = fides_options member name */
    int kind;
    size_t offset;      /* offsetof(fides_options, member) */
    int ranged;         /* the key is in OPTION_RANGES (constants.py:194-208) */
    double lo, hi;      /* Python ints 0 and 1 and np.inf: exact as doubles, so the */
    int lo_open, hi_open; /* float/int comparisons of :161-167 are these double ones */
} opt_def;

#define NUM(f, k, lo, hi, lo_open, hi_open) \
    { #f, k, offsetof(fides_options, f), 1, lo, hi, lo_open, hi_open }
#define OTHER(f, k) { #f, k, offsetof(fides_options, f), 0, 0.0, 0.0, 0, 0 }

/* All 16 options in Options order (constants.py:21-36), the order in which
 * fx_options_validate checks them (interfaces decision 6). */
static const opt_def opt_defs[] = {
    NUM(maxiter, K_INTEGRAL, 0.0, INFINITY, 0, 0),   /* :195 [0, inf] */
    NUM(maxtime, K_REAL, 0.0, INFINITY, 0, 0),       /* :196 [0, inf] */
    NUM(fatol, K_REAL, 0.0, INFINITY, 0, 0),         /* :197 [0, inf] */
    NUM(frtol, K_REAL, 0.0, INFINITY, 0, 0),         /* :198 [0, inf] */
    NUM(xtol, K_REAL, 0.0, INFINITY, 0, 0),          /* :199 [0, inf] */
    NUM(gatol, K_REAL, 0.0, INFINITY, 0, 0),         /* :200 [0, inf] */
    NUM(grtol, K_REAL, 0.0, INFINITY, 0, 0),         /* :201 [0, inf] */
    OTHER(subspace_solver, K_SUBSPACE),
    OTHER(stepback_strategy, K_STEPBACK),
    NUM(theta_max, K_REAL, 0.0, 1.0, 1, 0),          /* :202 (0, 1] */
    NUM(delta_init, K_REAL, 0.0, INFINITY, 1, 1),    /* :203 (0, inf) */
    NUM(mu, K_REAL, 0.0, 1.0, 0, 1),                 /* :204 [0, 1) */
    NUM(eta, K_REAL, 0.0, 1.0, 0, 1),                /* :205 [0, 1) */
    NUM(gamma1, K_REAL, 0.0, 1.0, 1, 1),             /* :206 (0, 1) */
    NUM(gamma2, K_REAL, 1.0, INFINITY, 1, 1),        /* :207 (1, inf) */
    OTHER(history_file, K_PATH),
};

/* The 13 numeric options in trace order (tracer.py:31-32 NUM_OPTIONS): Options order
 * without the two enums and history_file. */
static const char *const number_names[FX_NUM_OPTIONS] = {
    "maxiter", "maxtime", "fatol", "frtol", "xtol", "gatol", "grtol",
    "theta_max", "delta_init", "mu", "eta", "gamma1", "gamma2"
};

/* Options(option_key) (constants.py:124-129): NULL for a key that is not an Options value. */
static const opt_def *opt_lookup(const char *key)
{
    size_t i;

    if (key == NULL)
        return NULL;
    for (i = 0; i < COUNT(opt_defs); i++)
        if (strcmp(opt_defs[i].name, key) == 0)
            return &opt_defs[i];
    return NULL;
}

/* The member is read and written by memcpy: the bits of the double move unchanged,
 * -0.0 and NaN payloads included (tracer.py:188 writes float(-0.0) = 0x8000000000000000). */
static double get_number(const fides_options *o, const opt_def *d)
{
    double v;

    memcpy(&v, (const char *) o + d->offset, sizeof v);
    return v;
}

static void set_number(fides_options *o, const opt_def *d, double v)
{
    memcpy((char *) o + d->offset, &v, sizeof v);
}

static int get_enum(const fides_options *o, const opt_def *d)
{
    int v;

    memcpy(&v, (const char *) o + d->offset, sizeof v);
    return v;
}

static void set_enum(fides_options *o, const opt_def *d, int v)
{
    memcpy((char *) o + d->offset, &v, sizeof v);
}

/* _is_integral (constants.py:183-188): int(value) == value, False when int() raises.
 * int() raises ValueError for NaN and OverflowError for +-inf; for a finite double it
 * truncates exactly and the int == float comparison is exact, so the test is
 * trunc(v) == v (-0.0 passes: int(-0.0) == 0 == -0.0). */
static int is_integral(double v)
{
    return isfinite(v) && trunc(v) == v;
}

/* constants.py:161-167, the `or` chain in its order: np.isnan(v) or v < lo or v > hi or
 * (lo_open and v == lo) or (hi_open and v == hi). IEEE comparisons (-ffast-math is
 * never used): a NaN fails every comparison, hence the explicit isnan; -0.0 == 0 holds,
 * so -0.0 is rejected at the open lower ends (theta_max, delta_init, gamma1) and
 * accepted at the closed ones. */
static int out_of_range(double v, const opt_def *d)
{
    return isnan(v) || v < d->lo || v > d->hi || (d->lo_open && v == d->lo)
           || (d->hi_open && v == d->hi);
}

/* The checks of one numeric option, in the order of the loop body (constants.py:148-172):
 * the type check first, where only maxiter can fail (a double is a Real; for Integral,
 * :150 lets an integral value pass, so NaN and +-inf give TypeError, never ValueError),
 * then the range check. */
static int check_number(const opt_def *d, double v)
{
    if (d->kind == K_INTEGRAL && !is_integral(v))      /* :148-157, :183-188 */
        return FIDES_ERR_TYPE;
    if (d->ranged && out_of_range(v, d))               /* :159-172 */
        return FIDES_ERR_VALUE;
    return FIDES_OK;
}

/* validate_options (constants.py:103-180) on all 16 options in Options order. */
int fx_options_validate(const fides_options *o)
{
    size_t i;
    int rc;

    for (i = 0; i < COUNT(opt_defs); i++) {                /* :123 */
        const opt_def *d = &opt_defs[i];

        /* :133-146: the enum conversion comes before the type check; a member is
         * then an instance of its expected type, and enums have no range */
        if (d->kind == K_SUBSPACE) {
            if (fx_subspace_name(get_enum(o, d)) == NULL)
                return FIDES_ERR_VALUE;
            continue;
        }
        if (d->kind == K_STEPBACK) {
            if (fx_stepback_name(get_enum(o, d)) == NULL)
                return FIDES_ERR_VALUE;
            continue;
        }
        /* :148-157: NULL is None and a string is a str, both expected; no range */
        if (d->kind == K_PATH)
            continue;
        rc = check_number(d, get_number(o, d));
        if (rc != FIDES_OK)
            return rc;
    }
    /* :174-180: both are finite here (NaN failed its range check), mu > eta literally */
    if (o->mu > o->eta)
        return FIDES_ERR_VALUE;
    return FIDES_OK;
}

/* Optimizer.__init__ (minimize.py:332-339): get_option(SUBSPACE_DIM) == STEIHAUG and
 * get_option(STEPBACK_STRAT) == REFINE. */
int fx_options_check_init(const fides_options *o)
{
    if (o->subspace_solver == FIDES_SUBSPACE_SCG
        && o->stepback_strategy == FIDES_STEPBACK_REFINE)
        return FIDES_ERR_VALUE;
    return FIDES_OK;
}

/* options[key] = v, v a number of the C domain, with the loop body of validate_options
 * for this one key (constants.py:124-172). The checks run here, key by key, so set calls
 * in dict order meet the faults in fides' order (constants.py:123), whatever their class;
 * fx_options_validate then adds only mu > eta (interfaces decision 6). */
int fx_options_set_number(fides_options *o, const char *key, double v)
{
    const opt_def *d = opt_lookup(key);
    int rc;

    if (d == NULL)                        /* :124-129 unknown key */
        return FIDES_ERR_VALUE;
    if (d->kind == K_SUBSPACE || d->kind == K_STEPBACK)
        return FIDES_ERR_VALUE;           /* :137-146 Enum(number) has no member */
    if (d->kind == K_PATH)
        return FIDES_ERR_TYPE;            /* :148-157 a number is not str/PathLike/None */
    rc = check_number(d, v);              /* :148-172 integrality, then the range */
    if (rc != FIDES_OK)
        return rc;                        /* nothing stored on a fault */
    set_number(o, d, v);                  /* the bits of v: -0.0 stays -0.0 */
    return FIDES_OK;
}

/* options[key] = v, v a str, or Python None when v is NULL (constants.py:124-157). */
int fx_options_set_string(fides_options *o, const char *key, const char *v)
{
    const opt_def *d = opt_lookup(key);
    int value;

    if (d == NULL)                        /* :124-129 unknown key */
        return FIDES_ERR_VALUE;
    if (d->kind == K_SUBSPACE || d->kind == K_STEPBACK) {
        /* :137-146: Enum(v); None and every other name raise ValueError */
        int rc = d->kind == K_SUBSPACE ? fx_subspace_from_name(v, &value)
                                        : fx_stepback_from_name(v, &value);
        if (rc != FIDES_OK)
            return rc;
        set_enum(o, d, value);
        return FIDES_OK;
    }
    if (d->kind == K_PATH) {
        /* :121, :148-157: None and a str are both expected types, with no range. Every
         * use of the option is a truthiness test (minimize.py:448 -> :579-581, :562,
         * :565), so "" is None: it is stored as NULL. Any other string stores the
         * caller's pointer. A non-NULL path is not supported (P1e-D1); fides_create
         * reports after fides' own checks (decision 4, step 7), so it can never mask the
         * class of another key's fault. */
        o->history_file = v != NULL && v[0] == '\0' ? NULL : v;
        return FIDES_OK;
    }
    /* :148-157: neither a str nor None is a Real; for maxiter _is_integral(str) is
     * False too (int('5') == '5' is False, int('x') raises ValueError) */
    return FIDES_ERR_TYPE;
}

const char *fx_options_number_name(int i)
{
    return i >= 0 && i < FX_NUM_OPTIONS ? number_names[i] : NULL;
}

/* float(eff[o]) of tracer.py:188: the stored double, bit for bit. */
double fx_options_number(const fides_options *o, int i)
{
    if (i < 0 || i >= FX_NUM_OPTIONS)
        return NAN;
    return get_number(o, opt_lookup(number_names[i]));
}
