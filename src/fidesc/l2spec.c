/* fidesc L2 support (P1a Task 8; interfaces.md decision 8): the Hessian-name table
 * (docs/specs/trace-v1.md §5.2, harness/matrix.py:15-41 HESS), the mode names (trace-v1
 * §6), the run specification read back from the 22 header records of a reference trace
 * (trace-v1 §4.1, §5.1), the run-header and exit record writers (harness/tracer.py:180-193,
 * :216-230) and one whole L2 run (tracer.run_one, :180-230, with fides_minimize of
 * src/optimizer.c). In the library, so the ctypes tests reach every function; the
 * driver tools/fidesc_l2.c only adds the libfidesprob callbacks and the line loop.
 *
 * Bit-exactness hazards handled here:
 * - Every double of a run header comes from its 16-hex-digit bit pattern (trace-v1 §3),
 *   never from a decimal, so -0.0, infinities and NaN payloads survive the round trip
 *   and the re-emitted header equals the reference byte for byte (trace-v1 §5.1).
 * - The options are stored as read, without fides' validation: fides_create validates
 *   them, so a header with an option fides rejects gives fides' error class, not a
 *   parse failure (P1d gap configs). With several invalid options the class is that of
 *   the first faulty member in Options order, which differs from fides (first faulty key
 *   in dict order) only when maxiter is non-integral and an earlier dict key has a range
 *   or enum fault.
 * - Python writes the integer options of DEFAULT_OPTIONS and of the matrix (xtol=0,
 *   grtol=0, gamma2=2, fatol=0, maxiter=5) as float(v); fides converts the int operand
 *   to float64 wherever it uses it (NEP 50), so the double from the header is the value
 *   fides computes with (trace-v1 §5.1). test_c_setup.py pins gamma2 and grtol.
 * - The scheme parameters are the constructor defaults (fides_hessian_update_init,
 *   Task 6) overlaid with the arguments matrix.HESS passes; an inner scheme is built by
 *   its own constructor, so an SR1 inner carries inner_phi 0.0 and
 *   inner_enforce_curv_cond 0 (SR1 has neither attribute; fidesc_ffi.hess_update_of). */
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "fidesc_internal.h"

/* ---- Hessian scheme names (trace-v1 §5.2; harness/matrix.py:15-41) ----------------- */

enum { SET_PHI = 1, SET_SWITCH_ITERATION = 2, SET_SWITCH_THRESHOLD = 4, SET_NO_CURV_COND = 8 };

static const struct hess_name {
    const char *name;         /* matrix.HESS key */
    int kind;                 /* the class matrix.HESS constructs */
    int inner;                /* its happ argument (hybrids, FX); FIDES_HU_NONE: none */
    int set;                  /* SET_*: arguments matrix.HESS passes explicitly */
    double phi;               /* Broyden(phi), SSM(phi), TSSM(phi) */
    long switch_iteration;    /* HybridFixed(..., switch_iteration=) */
    double switch_threshold;  /* HybridFraction(..., switch_threshold=) */
} HESS_NAMES[] = {           /* matrix.py:15-41, in its order */
    {"none", FIDES_HU_NONE, FIDES_HU_NONE, 0, 0.0, 0, 0.0},                  /* lambda: None */
    {"bfgs", FIDES_HU_BFGS, FIDES_HU_NONE, 0, 0.0, 0, 0.0},                  /* fides.BFGS */
    {"sr1", FIDES_HU_SR1, FIDES_HU_NONE, 0, 0.0, 0, 0.0},                    /* fides.SR1 */
    {"dfp", FIDES_HU_DFP, FIDES_HU_NONE, 0, 0.0, 0, 0.0},                    /* fides.DFP */
    {"bg", FIDES_HU_BG, FIDES_HU_NONE, 0, 0.0, 0, 0.0},                      /* fides.BG */
    {"bb", FIDES_HU_BB, FIDES_HU_NONE, 0, 0.0, 0, 0.0},                      /* fides.BB */
    {"broyden05", FIDES_HU_BROYDEN, FIDES_HU_NONE, SET_PHI, 0.5, 0, 0.0},    /* Broyden(0.5) */
    {"hybfix_bfgs", FIDES_HU_HYBRID_FIXED, FIDES_HU_BFGS, 0, 0.0, 0, 0.0},   /* HybridFixed(BFGS()) */
    {"hybfix_sr1", FIDES_HU_HYBRID_FIXED, FIDES_HU_SR1, 0, 0.0, 0, 0.0},     /* HybridFixed(SR1()) */
    {"hybfrac_bfgs", FIDES_HU_HYBRID_FRACTION, FIDES_HU_BFGS, 0, 0.0, 0, 0.0},  /* HybridFraction(BFGS()) */
    {"hybfrac_sr1", FIDES_HU_HYBRID_FRACTION, FIDES_HU_SR1, 0, 0.0, 0, 0.0},    /* HybridFraction(SR1()) */
    {"hybfix_sr1_sw2", FIDES_HU_HYBRID_FIXED, FIDES_HU_SR1, SET_SWITCH_ITERATION, 0.0, 2, 0.0},
                                              /* HybridFixed(SR1(), switch_iteration=2) */
    {"hybfrac_sr1_t0", FIDES_HU_HYBRID_FRACTION, FIDES_HU_SR1, SET_SWITCH_THRESHOLD, 0.0, 0, 0.0},
                                              /* HybridFraction(SR1(), switch_threshold=0.0) */
    {"fx_bfgs", FIDES_HU_FX, FIDES_HU_BFGS, 0, 0.0, 0, 0.0},                 /* FX(BFGS()) */
    {"fx_sr1", FIDES_HU_FX, FIDES_HU_SR1, 0, 0.0, 0, 0.0},                   /* FX(SR1()) */
    {"ssm0", FIDES_HU_SSM, FIDES_HU_NONE, SET_PHI, 0.0, 0, 0.0},             /* SSM(0.0) */
    {"ssm05", FIDES_HU_SSM, FIDES_HU_NONE, SET_PHI, 0.5, 0, 0.0},            /* SSM(0.5) */
    {"ssm1", FIDES_HU_SSM, FIDES_HU_NONE, SET_PHI, 1.0, 0, 0.0},             /* SSM(1.0) */
    {"tssm0", FIDES_HU_TSSM, FIDES_HU_NONE, SET_PHI, 0.0, 0, 0.0},           /* TSSM(0.0) */
    {"tssm05", FIDES_HU_TSSM, FIDES_HU_NONE, SET_PHI, 0.5, 0, 0.0},          /* TSSM(0.5) */
    {"tssm1", FIDES_HU_TSSM, FIDES_HU_NONE, SET_PHI, 1.0, 0, 0.0},           /* TSSM(1.0) */
    {"gnsbfgs", FIDES_HU_GNSBFGS, FIDES_HU_NONE, 0, 0.0, 0, 0.0},            /* fides.GNSBFGS */
    {"hybfrac_bfgs_t05", FIDES_HU_HYBRID_FRACTION, FIDES_HU_BFGS, SET_SWITCH_THRESHOLD, 0.0, 0, 0.5},
                                              /* HybridFraction(BFGS(), switch_threshold=0.5) */
    {"bfgs_nocurv", FIDES_HU_BFGS, FIDES_HU_NONE, SET_NO_CURV_COND, 0.0, 0, 0.0},
                                              /* BFGS(enforce_curv_cond=False) */
    {"fx_bb", FIDES_HU_FX, FIDES_HU_BB, 0, 0.0, 0, 0.0},                     /* FX(BB()) */
};

#define N_HESS_NAMES ((int) (sizeof HESS_NAMES / sizeof HESS_NAMES[0]))

int fx_hess_config_by_name(const char *name, fides_hessian_update *hu)
{
    const struct hess_name *e = NULL;
    fides_hessian_update in;
    int i;

    if (name == NULL || hu == NULL)
        return FIDES_ERR_VALUE;
    for (i = 0; i < N_HESS_NAMES; i++)
        if (strcmp(HESS_NAMES[i].name, name) == 0)
            e = &HESS_NAMES[i];
    if (e == NULL)
        return FIDES_ERR_VALUE;
    fides_hessian_update_init(hu, e->kind);   /* the constructor defaults; NONE: all zero */
    if (e->inner != FIDES_HU_NONE) {          /* happ = <inner>() with its own defaults */
        fides_hessian_update_init(&in, e->inner);
        hu->inner = in.kind;
        hu->inner_phi = in.phi;
        hu->inner_enforce_curv_cond = in.enforce_curv_cond;
    }
    if (e->set & SET_PHI)
        hu->phi = e->phi;
    if (e->set & SET_SWITCH_ITERATION)
        hu->switch_iteration = e->switch_iteration;
    if (e->set & SET_SWITCH_THRESHOLD)
        hu->switch_threshold = e->switch_threshold;
    if (e->set & SET_NO_CURV_COND)            /* BFGS(enforce_curv_cond=False) */
        hu->enforce_curv_cond = 0;
    return FIDES_OK;
}

const char *fx_hess_name(int i)
{
    return i >= 0 && i < N_HESS_NAMES ? HESS_NAMES[i].name : NULL;
}

/* ---- modes (trace-v1 §6) ---------------------------------------------------------- */

static const char *const MODE_NAMES[] = {"fg", "fgh", "res"};  /* FIDES_FUN_FG, _FGH, _RES */

int fx_fun_kind_from_mode(const char *mode, int *kind)
{
    int i;

    if (mode == NULL || kind == NULL)
        return FIDES_ERR_VALUE;
    for (i = 0; i < 3; i++)
        if (strcmp(MODE_NAMES[i], mode) == 0) {
            *kind = i;
            return FIDES_OK;
        }
    return FIDES_ERR_VALUE;
}

const char *fx_mode_name(int kind)
{
    return kind >= FIDES_FUN_FG && kind <= FIDES_FUN_RES ? MODE_NAMES[kind] : NULL;
}

/* ---- run specification (trace-v1 §4.1, §5.1) ------------------------------------- */

#define RS_HEADER 22          /* records of a run header (trace-v1 §4.1) */
#define RS_MAX_N 1000000      /* sanity bound on a vd<n> length */

void fx_runspec_init(fx_runspec *rs)
{
    memset(rs, 0, sizeof *rs);
}

void fx_runspec_free(fx_runspec *rs)
{
    free(rs->lb);
    free(rs->ub);
    free(rs->x0);
    memset(rs, 0, sizeof *rs);
}

/* The field of numeric option i in trace order (tracer.py:31-32 NUM_OPTIONS; the names
 * come from fx_options_number_name, Task 4). */
static double *option_field(fides_options *o, int i)
{
    switch (i) {
    case 0: return &o->maxiter;
    case 1: return &o->maxtime;
    case 2: return &o->fatol;
    case 3: return &o->frtol;
    case 4: return &o->xtol;
    case 5: return &o->gatol;
    case 6: return &o->grtol;
    case 7: return &o->theta_max;
    case 8: return &o->delta_init;
    case 9: return &o->mu;
    case 10: return &o->eta;
    case 11: return &o->gamma1;
    case 12: return &o->gamma2;
    default: return NULL;
    }
}

/* A value token of type s: printable ASCII without blanks (tracefmt.py:48-52). */
static int is_token(const char *s)
{
    if (*s == '\0')
        return 0;
    for (; *s; s++)
        if ((unsigned char) *s < 0x21 || (unsigned char) *s > 0x7e)
            return 0;
    return 1;
}

/* A double token: exactly 16 lowercase hex digits (trace-v1 §3), its bits into *x. */
static int parse_hexd(const char *s, double *x)
{
    uint64_t u = 0;
    int i;

    for (i = 0; i < 16; i++) {
        char ch = s[i];
        int d;
        if (ch >= '0' && ch <= '9')
            d = ch - '0';
        else if (ch >= 'a' && ch <= 'f')
            d = ch - 'a' + 10;
        else
            return 0;
        u = (u << 4) | (uint64_t) d;
    }
    if (s[16] != '\0')
        return 0;
    memcpy(x, &u, sizeof *x);
    return 1;
}

/* A decimal integer as str(int(v)) writes it: optional '-', no '+', no leading zeros
 * (trace-v1 §3), within [lo, hi]. */
static int parse_long(const char *s, long lo, long hi, long *v)
{
    int neg = 0, digits = 0;
    long acc = 0;

    if (*s == '-') {
        neg = 1;
        s++;
    }
    if (s[0] == '0' && (s[1] != '\0' || neg))
        return 0;                 /* "007", "-0" */
    for (; *s; s++) {
        if (*s < '0' || *s > '9' || ++digits > 12)
            return 0;
        acc = acc * 10 + (*s - '0');
    }
    if (digits == 0)
        return 0;
    if (neg)
        acc = -acc;
    if (acc < lo || acc > hi)
        return 0;
    *v = acc;
    return 1;
}

/* Splits buf at single blanks into at most max tokens; -1 for an empty token (two
 * blanks, a leading or trailing blank) or more than max tokens. */
static int split(char *buf, char **tok, int max)
{
    int n = 0;
    char *p = buf;

    for (;;) {
        char *q = strchr(p, ' ');
        if (q != NULL)
            *q = '\0';
        if (*p == '\0' || n == max)
            return -1;
        tok[n++] = p;
        if (q == NULL)
            return n;
        p = q + 1;
    }
}

/* Header record k (2..22) of trace-v1 §4.1 from its tokens; 0 if malformed. */
static int parse_record(fx_runspec *rs, int k, char **tok, int ntok)
{
    const char *key = tok[2], *typ = tok[3];
    char want[32];
    long v;
    int i;

    if (k == 2) {                                   /* 0 run problem i <id> */
        if (strcmp(key, "problem") != 0 || strcmp(typ, "i") != 0 || ntok != 5 ||
            !parse_long(tok[4], -2147483647L - 1, 2147483647L, &v))
            return 0;
        rs->problem = (int) v;
        return 1;
    }
    if (k == 3) {                                   /* 0 run mode s <res|fgh|fg> */
        int kind;
        if (strcmp(key, "mode") != 0 || strcmp(typ, "s") != 0 || ntok != 5 ||
            fx_fun_kind_from_mode(tok[4], &kind) != FIDES_OK)
            return 0;
        strcpy(rs->mode, tok[4]);                   /* at most "fgh" */
        return 1;
    }
    if (k == 4) {                                   /* 0 run hess s <§5.2 name> */
        fides_hessian_update hu;
        if (strcmp(key, "hess") != 0 || strcmp(typ, "s") != 0 || ntok != 5 ||
            strlen(tok[4]) >= sizeof rs->hess ||
            fx_hess_config_by_name(tok[4], &hu) != FIDES_OK)
            return 0;
        strcpy(rs->hess, tok[4]);
        return 1;
    }
    if (k >= 5 && k <= 17) {                        /* 0 run opt.<name> d <hex> */
        i = k - 5;
        snprintf(want, sizeof want, "opt.%s", fx_options_number_name(i));
        if (strcmp(key, want) != 0 || strcmp(typ, "d") != 0 || ntok != 5 ||
            !parse_hexd(tok[4], option_field(&rs->options, i)))
            return 0;
        return 1;
    }
    if (k == 18)                                    /* 0 run opt.subspace_solver s */
        return strcmp(key, "opt.subspace_solver") == 0 && strcmp(typ, "s") == 0 &&
               ntok == 5 && fx_subspace_from_name(tok[4], &rs->options.subspace_solver) == FIDES_OK;
    if (k == 19)                                    /* 0 run opt.stepback_strategy s */
        return strcmp(key, "opt.stepback_strategy") == 0 && strcmp(typ, "s") == 0 &&
               ntok == 5 && fx_stepback_from_name(tok[4], &rs->options.stepback_strategy) == FIDES_OK;
    if (k >= 20 && k <= 22) {                       /* 0 run lb|ub|x0 vd<n> <n hex> */
        static const char *const names[] = {"lb", "ub", "x0"};
        double **dst = k == 20 ? &rs->lb : k == 21 ? &rs->ub : &rs->x0;
        if (strcmp(key, names[k - 20]) != 0 || strncmp(typ, "vd", 2) != 0 ||
            !parse_long(typ + 2, 1, RS_MAX_N, &v))
            return 0;
        if ((k == 20 && v != ntok - 4) || (k > 20 && (v != rs->n || ntok - 4 != rs->n)))
            return 0;                               /* count, or lb/ub/x0 lengths disagree */
        if (k == 20)
            rs->n = (int) v;
        *dst = malloc((size_t) v * sizeof(double));
        if (*dst == NULL)
            return 0;
        for (i = 0; i < (int) v; i++)
            if (!parse_hexd(tok[4 + i], &(*dst)[i]))
                return 0;
        return 1;
    }
    return 0;
}

int fx_runspec_feed(fx_runspec *rs, const char *line)
{
    size_t len;
    char *buf = NULL, **tok = NULL;
    int ntok, ok = 0, maxtok;

    if (rs == NULL || line == NULL)
        return FX_RS_BAD;
    len = strlen(line);
    if (len > 0 && line[len - 1] == '\n')
        len--;
    if (len == 0 || line[0] == '#' || strspn(line, " \t\r\n\v\f") >= len)
        return FX_RS_MORE;                  /* blank or comment (tracefmt.py:146-150, :189) */
    if (len < 6 || memcmp(line, "0 run ", 6) != 0) {
        if (rs->nrec >= 1 && rs->nrec < RS_HEADER)
            goto bad;                       /* a header is 22 consecutive records */
        return FX_RS_MORE;                  /* a record outside a header */
    }
    buf = malloc(len + 1);
    maxtok = (int) (len / 2) + 2;
    tok = malloc((size_t) maxtok * sizeof *tok);
    if (buf == NULL || tok == NULL)
        goto bad;
    memcpy(buf, line, len);
    buf[len] = '\0';
    ntok = split(buf, tok, maxtok);
    if (ntok < 5)
        goto bad;
    if (strcmp(tok[2], "id") == 0) {        /* record 1: 0 run id s <run id> */
        if (rs->nrec >= 1 && rs->nrec < RS_HEADER)
            goto bad;                       /* the previous header is incomplete */
        fx_runspec_free(rs);
        if (strcmp(tok[3], "s") != 0 || ntok != 5 || !is_token(tok[4]) ||
            strlen(tok[4]) >= sizeof rs->run_id)
            goto bad;
        strcpy(rs->run_id, tok[4]);
        fides_options_default(&rs->options);   /* every field is overwritten below;
                                                  history_file stays NULL */
        rs->nrec = 1;
        free(tok);
        free(buf);
        return FX_RS_MORE;
    }
    if (rs->nrec < 1 || rs->nrec >= RS_HEADER)
        goto bad;                           /* a run record outside a header */
    ok = parse_record(rs, rs->nrec + 1, tok, ntok);
    free(tok);
    free(buf);
    if (!ok) {
        fx_runspec_free(rs);
        return FX_RS_BAD;
    }
    rs->nrec++;
    return rs->nrec == RS_HEADER ? FX_RS_DONE : FX_RS_MORE;
bad:
    free(tok);
    free(buf);
    fx_runspec_free(rs);
    return FX_RS_BAD;
}

/* ---- run header and exit records ------------------------------------------------- */

#define TRY(call) do { int st_ = (call); if (st_ != FIDES_OK) return st_; } while (0)

int fx_trace_run_header(fx_trace *tw, const fx_runspec *rs)
{
    char key[32];
    int i;

    if (tw == NULL || rs == NULL || rs->nrec != RS_HEADER)
        return FIDES_ERR_VALUE;
    TRY(fx_trace_s(tw, 0, "run", "id", rs->run_id));                    /* tracer.py:181 */
    TRY(fx_trace_i(tw, 0, "run", "problem", rs->problem));              /* :182 */
    TRY(fx_trace_s(tw, 0, "run", "mode", rs->mode));                    /* :183 */
    TRY(fx_trace_s(tw, 0, "run", "hess", rs->hess));                    /* :184 */
    for (i = 0; i < FX_NUM_OPTIONS; i++) {                              /* :187-188 */
        snprintf(key, sizeof key, "opt.%s", fx_options_number_name(i));
        TRY(fx_trace_d(tw, 0, "run", key, fx_options_number(&rs->options, i)));
    }
    TRY(fx_trace_s(tw, 0, "run", "opt.subspace_solver",                 /* :189 */
                   fx_subspace_name(rs->options.subspace_solver)));
    TRY(fx_trace_s(tw, 0, "run", "opt.stepback_strategy",               /* :190 */
                   fx_stepback_name(rs->options.stepback_strategy)));
    TRY(fx_trace_vd(tw, 0, "run", "lb", rs->n, rs->lb, 1));             /* :191 */
    TRY(fx_trace_vd(tw, 0, "run", "ub", rs->n, rs->ub, 1));             /* :192 */
    TRY(fx_trace_vd(tw, 0, "run", "x0", rs->n, rs->x0, 1));             /* :193 */
    return FIDES_OK;
}

int fx_trace_exit(fx_trace *tw, int status, long nfev, const fides_result *res, int n)
{
    if (tw == NULL || n < 1)
        return FIDES_ERR_VALUE;
    TRY(fx_trace_s(tw, FX_IT_E, "exit", "status", fides_status_name(status)));  /* :216 */
    TRY(fx_trace_i(tw, FX_IT_E, "exit", "nfev", nfev));                        /* :217 */
    if (res == NULL)                                    /* :218-219 opt is None */
        return FIDES_OK;
    TRY(fx_trace_i(tw, FX_IT_E, "exit", "exitflag", res->exitflag));           /* :220 */
    TRY(fx_trace_i(tw, FX_IT_E, "exit", "iterations", res->iterations));       /* :221 */
    if (res->initialized) {                                                     /* :222 */
        TRY(fx_trace_d(tw, FX_IT_E, "exit", "fval", res->fval));               /* :223 */
        TRY(fx_trace_vd(tw, FX_IT_E, "exit", "x", n, res->x, 1));              /* :224 */
        TRY(fx_trace_vd(tw, FX_IT_E, "exit", "grad", n, res->grad, 1));        /* :225 */
        TRY(fx_trace_md(tw, FX_IT_E, "exit", "hess", n, n, res->hess, FX_ROW)); /* :226 */
    }
    TRY(fx_trace_d(tw, FX_IT_E, "exit", "fval_min", res->fval_min));           /* :227 */
    if (isfinite(res->fval_min)) {                                              /* :228 */
        TRY(fx_trace_vd(tw, FX_IT_E, "exit", "x_min", n, res->x_min, 1));      /* :229 */
        TRY(fx_trace_vd(tw, FX_IT_E, "exit", "grad_min", n, res->grad_min, 1)); /* :230 */
    }
    return FIDES_OK;
}

/* ---- one L2 run (tracer.run_one, tracer.py:180-230) ------------------------------ */

static int harness_failure(int status)
{
    return status == FIDES_ERR_CALLBACK || status == FIDES_ERR_NOMEM ||
           status == FIDES_ERR_BLAS;
}

int fx_l2_run_monitor(fx_trace *tw, const fx_runspec *rs, const fides_fun *fun, int m,
                      int *run_status, uint64_t *paths, unsigned *hu_paths,
                      fides_monitor_fn monitor, void *monitor_ctx)
{
    fides_hessian_update hu;
    fides_optimizer *opt = NULL;
    fides_result res;
    int kind, status, st;

    if (paths != NULL)
        *paths = 0;
    if (hu_paths != NULL)
        *hu_paths = 0;
    if (tw == NULL || rs == NULL || fun == NULL || rs->nrec != RS_HEADER ||
        fx_fun_kind_from_mode(rs->mode, &kind) != FIDES_OK || fun->kind != kind ||
        fx_hess_config_by_name(rs->hess, &hu) != FIDES_OK)
        return FIDES_ERR_VALUE;
    TRY(fx_trace_run_header(tw, rs));                                   /* :181-193 */
    status = fides_create(&opt, rs->n, m, rs->lb, rs->ub, fun,          /* :208-210 */
                          hu.kind == FIDES_HU_NONE ? NULL : &hu, &rs->options);
    if (status != FIDES_OK) {
        if (run_status != NULL)
            *run_status = status;
        if (harness_failure(status))
            return status;
        TRY(fx_trace_exit(tw, status, 0, NULL, rs->n));                 /* :216-219 */
        return fx_trace_status(tw);
    }
    fx_optimizer_set_trace(opt, tw);
    /* P1d Task 10: the run's monitor (NULL: none). fides_create left the optimizer idle,
     * so fides_set_monitor cannot refuse here. */
    (void) fides_set_monitor(opt, monitor, monitor_ctx);
    /* :211 opt.minimize(run.x0): the setup (minimize.py:447-495), then the loop (:497-563) */
    status = fides_minimize(opt, rs->x0, NULL, 0, &res);
    if (run_status != NULL)
        *run_status = status;
    if (paths != NULL)
        *paths = opt->paths;
    if (hu_paths != NULL)
        *hu_paths = opt->hu_paths;
    if (harness_failure(status)) {
        fides_destroy(opt);
        return status;
    }
    st = fx_trace_exit(tw, status, res.nfev, &res, rs->n);              /* :216-230 */
    fides_destroy(opt);
    if (st != FIDES_OK)
        return st;
    return fx_trace_status(tw);
}

int fx_l2_run_paths(fx_trace *tw, const fx_runspec *rs, const fides_fun *fun, int m,
                    int *run_status, uint64_t *paths, unsigned *hu_paths)
{
    return fx_l2_run_monitor(tw, rs, fun, m, run_status, paths, hu_paths, NULL, NULL);
}

int fx_l2_run(fx_trace *tw, const fx_runspec *rs, const fides_fun *fun, int m,
              int *run_status)
{
    return fx_l2_run_paths(tw, rs, fun, m, run_status, NULL, NULL);
}
