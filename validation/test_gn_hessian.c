/* Checks the Gauss-Newton Hessian construction against a hand-computed 2*J^T*J,
 * using the REAL Jacobian layout.
 *
 * The layout is documented in the benchmark's own source
 * (benchmarks/systemsBiology/biopredynbench-main/source/src/setup_benchmarks.c):
 *
 *     Jacobian (column-major)
 *     g[j] = sum_i J[i + j*m] * r[i]
 *
 * that is, J(i,j) = J[i + j*m] with i = residual (< m), j = parameter (< n).
 * m != n is used on purpose: with m == n the two conventions coincide and the
 * test would tell nothing apart. */
#include <stdio.h>
#include <string.h>

extern void dsyrk_(const char *uplo, const char *trans, const int *n,
                   const int *k, const double *alpha, const double *a,
                   const int *lda, const double *beta, double *c,
                   const int *ldc);

#define N 3     /* parameters */
#define M 4     /* residuals  */

static int check_against(const char *what, const double *H, const double *Ref) {
    int i, wrong = 0;
    for (i = 0; i < N * N; i++)
        if (H[i] != Ref[i]) wrong++;
    printf("%-46s %d of %d elements wrong\n", what, wrong, N * N);
    return wrong;
}

static void show(const char *t, const double *H) {
    int i, j;
    printf("%s\n", t);
    for (i = 0; i < N; i++) {
        printf("   ");
        for (j = 0; j < N; j++) printf("%10.1f", H[j * N + i]);
        printf("\n");
    }
}

int main(void) {
    /* J column-major m x n: J(i,j) = J[i + j*M] */
    double J[M * N];
    double H[N * N], Ref[N * N];
    const double alpha = 2.0, beta = 0.0;
    int i, j, l, n = N, m = M;

    for (j = 0; j < N; j++)
        for (i = 0; i < M; i++)
            J[i + j * M] = (double)(i + 1) * (j + 2);   /* something asymmetric */

    /* reference: Ref = 2 * J^T * J */
    for (i = 0; i < N; i++)
        for (j = 0; j < N; j++) {
            double s = 0;
            for (l = 0; l < M; l++) s += J[l + i * M] * J[l + j * M];
            Ref[j * N + i] = 2.0 * s;
        }
    show("REFERENCE  2*J^T*J:", Ref);

    /* --- (a) as it stands: trans="N", lda=n, assuming J is row-major --- */
    memset(H, 0, sizeof H);
    dsyrk_("U", "N", &n, &m, &alpha, J, &n, &beta, H, &n);
    for (i = 0; i < N; i++)
        for (j = i + 1; j < N; j++)
            H[i * N + j] = H[j * N + i];
    show("(a) trans=N lda=n  (current code):", H);
    int bad_a = check_against("(a) trans=N lda=n", H, Ref);

    /* --- (b) proposed: trans="T", lda=m, which is the real layout --- */
    memset(H, 0, sizeof H);
    dsyrk_("U", "T", &n, &m, &alpha, J, &m, &beta, H, &n);
    for (i = 0; i < N; i++)
        for (j = i + 1; j < N; j++)
            H[i * N + j] = H[j * N + i];
    show("(b) trans=T lda=m  (proposed):", H);
    int bad_b = check_against("(b) trans=T lda=m", H, Ref);

    printf("\n%s\n", bad_b == 0 ? "Proposal (b) reproduces 2*J^T*J."
                                : "Proposal (b) ALSO fails: needs review.");
    return bad_b != 0;
}
