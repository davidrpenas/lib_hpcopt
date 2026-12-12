/** 
 * @file:   ggn.c
 * @author: Damjan Cicin-Sain
 * @email:  damjan.cicin@crg.es
 *
 * Created on Apr 30, 2014, 12:10 PM
 */


#include <string.h>
#include <stdlib.h>
#include <math.h>
#include <stdio.h>
#include "ggn.h"
#include <unistd.h>


/* This is the model function that gets in input an array of parameters and the size of that array 
and returns the score. 
 * IMPORTANT:
 * The mask array defines which model parameters are we optimizing on, so the number of parameters (elements of 
 * the array x) has to correspond to the number of ones in the array mask;
of ones in the mask array. */


/* --- B6 computes residuals at every evaluation and used to discard them.
 * They are kept here so that R can be exposed (and from it J by finite
 * differences, g = 2 J^T R and the Gauss-Newton Hessian 2 J^T J), as in AMIGO. --- */
static double *g_b6_resid = NULL;
static int     g_b6_nres  = 0;

int b6_size_residual(void) { return g_b6_nres; }

/* A malloc'd copy of the residuals of the LAST call to ggn (NULL if none). */
double *b6_get_residuals(int *n)
{
    if (n) *n = g_b6_nres;
    if (!g_b6_resid || g_b6_nres <= 0) return NULL;
    double *out = (double *) malloc(g_b6_nres * sizeof(double));
    if (!out) return NULL;
    memcpy(out, g_b6_resid, g_b6_nres * sizeof(double));
    return out;
}

/* Residual Jacobian of B6, computed by the model itself.
 *
 * B6 has no sensitivities: its CVODES uses only CVodeInit/CVode, without a
 * single call to CVodeSensInit. So J is built by forward finite differences
 * on the residuals it already exposes, but IN HERE, so that the model hands
 * over R and J like the other benchmarks and dn2gb means the same for all.
 *
 * MIND Trunc: ggn() applies x[i] = Trunc(x[i], 5) = floor(x*1e5)/1e5, an
 * ABSOLUTE grid of 1e-5. A step below that is erased and the column would come
 * out zero without a word. So the step starts at 1e-3 and the REAL step left
 * after the truncation is measured.
 *
 * Output: COLUMN-MAJOR m x n (J[i + j*m] = dR_i/dx_j), malloc'd; the caller
 * frees it. Returns NULL if there are no residuals.
 */
double *b6_get_jacobian(double *x, int size, int *m_out, int *n_out)
{
    const double GRID = 1e-5;          /* grid step of Trunc(x,5) */
    int i, j;

    if (m_out) *m_out = 0;
    if (n_out) *n_out = 0;

    /* base evaluation; ggn leaves x already truncated */
    (void) ggn(x, size);
    if (!g_b6_resid || g_b6_nres <= 0) return NULL;

    const int m = g_b6_nres;
    double *R0 = (double *) malloc((size_t) m * sizeof(double));
    double *x0 = (double *) malloc((size_t) size * sizeof(double));
    if (!R0 || !x0) { free(R0); free(x0); return NULL; }
    memcpy(R0, g_b6_resid, (size_t) m * sizeof(double));
    memcpy(x0, x, (size_t) size * sizeof(double));

    double *J = (double *) malloc((size_t) m * size * sizeof(double));
    if (!J) { free(R0); free(x0); return NULL; }

    for (j = 0; j < size; ++j) {
        double h = 1e-3;               /* 100 times the grid step */
        double h_act = 0.0;
        int attempt;

        for (attempt = 0; attempt < 4; ++attempt) {
            memcpy(x, x0, (size_t) size * sizeof(double));
            x[j] = x0[j] + h;
            (void) ggn(x, size);       /* truncates x[j] to the grid */
            h_act = x[j] - x0[j];
            if (h_act > 0.5 * GRID) break;   /* the step survived */
            h *= 10.0;                 /* the truncation swallowed it */
        }

        if (h_act <= 0.0 || !g_b6_resid || g_b6_nres != m) {
            for (i = 0; i < m; ++i) J[i + (long) j * m] = 0.0;
            continue;
        }
        for (i = 0; i < m; ++i)
            J[i + (long) j * m] = (g_b6_resid[i] - R0[i]) / h_act;
    }

    /* leave x and the internal state as they were */
    memcpy(x, x0, (size_t) size * sizeof(double));
    (void) ggn(x, size);

    free(R0);
    free(x0);
    if (m_out) *m_out = m;
    if (n_out) *n_out = size;
    return J;
}


double ggn(double x[], int size) {    //we need to pass also the number of parameters
    static double y;
    //mask corresponds to the data (parameters, mask) in the input file
    static int mask[56] = {1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 0, 1, 1, 1, 0, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 0, 0, 0, 0};
    static int i, masksize;    
    static int init = 1;    /* init = 1 means 'initialization loop' */
    static int jacobian = 0;    /* set this if you need the Jacobian matrix */
    static Files files;
    static char* inputfileB6 =  "./source/benchmarks/systemsBiology/BioPredyn/B6/dm_hkgn53_wls_5_003";


//    static char* inputfile =  "dm_hkgn53_wls_5_003";
    static int nParm;  // number of parameters of the problem - this corresponds to the number of ones in the mask.

    masksize = 56; //sizeof(mask) / sizeof(int);
    nParm=0;    
    for (i = 0; i<masksize; i++) {
        if (mask[i] == 1) {
            nParm++;
        }
    }
    
    ScoreOutput out;
    
    out.score = 1e38;       /*start with a very large number*/
    out.penalty = 0;
    out.size_resid_arr = 0;
    out.jacobian = NULL;
    out.residuals = NULL;
    
    
    /* allocate memory for static file names */
    files.inputfile = ( char * ) calloc( MAX_RECORD, sizeof( char ) );
    files.statefile = ( char * ) calloc( MAX_RECORD, sizeof( char ) );

    if (size != nParm) {
        printf("WRONG number of parameters: must correspond to the number of ones in the mask array \n");
        init = 0;
        free(files.inputfile);
        free(files.statefile);
        free(out.jacobian);
        free(out.residuals); 
        y = 1e38;
        return y;
    } 
    
    
    for (i=0; i<nParm; i++) {
        x[i] = Trunc(x[i], 5);      /*this is needed to avoid errors due to lack of precision*/
    }
           
    strcpy( files.inputfile, inputfileB6);
    sprintf( files.statefile, "%s.state", files.inputfile );

    MoveX(x, mask, &out, &files, init, jacobian, 1); /* Solvers: 0 Rkck, 1 Krylov-Band */
    /* Diagnostics (B6_DEBUG): whether Score() produces residuals and whether
     * the first call (init=1) behaves differently. */
    if (getenv("B6_DEBUG")) {
        fprintf(stderr, "[b6] init=%d score=%.8g penalty=%.8g size_resid_arr=%d residuals=%s\n",
                init, out.score, out.penalty, out.size_resid_arr,
                out.residuals ? "no-NULL" : "NULL");
    }
    //printf("SCORE %lf\n", out.score);
    if (out.score < 0) {    /* maybe eliminate later and deal only with 1e38 */
        printf("OUT_OF_BOUND - setting score to 0 and penalty to 1e38\n");
        out.score = 0;
        out.penalty = 1e38;
    }
   // y = out.score + out.penalty; /*comment this to test without penalties*/
    y = out.score ;   
    init = 0;
    free(files.inputfile);
    free(files.statefile);
    /* keep a copy of the residuals before they are freed */
    if (out.residuals && out.size_resid_arr > 0) {
        if (g_b6_nres != out.size_resid_arr) {
            g_b6_resid = (double *) realloc(g_b6_resid, out.size_resid_arr * sizeof(double));
            g_b6_nres  = g_b6_resid ? out.size_resid_arr : 0;
        }
        if (g_b6_resid) memcpy(g_b6_resid, out.residuals, g_b6_nres * sizeof(double));
    }
    free(out.jacobian);
    free(out.residuals);
    return y;
}

/*
void returnlowerbound(double * LB) {
     int i;
     for (i=0;i<4;i++) {
        LB[i]=10.0;
     }
     for (i=4;i<33;i++){
        LB[i]=-2.0;
     }
    
     for (i=33;i<37;i++) {
        LB[i]=5.0;
     }

}*/



void returnlowerbound(double * LB) {
     int i;
     for (i=0;i<4;i++) {
        LB[i]=10.0;
     }
     for (i=4;i<33;i++){
        LB[i]=-2.0;
     }

     for (i=33;i<37;i++) {
        LB[i]=5.0;
     }

//     printf("LOAD LB -->");
//     for (i=0;i<37;i++) printf("%lf ", LB[i]);
//     printf("\n");
}

void returnupperbound(double *UB) {
     int i;
     for (i=0;i<4;i++) {
        UB[i]=30.0;
     }
     for (i=4;i<33;i++){
        UB[i]=2.0;
     }
     for (i=33;i<37;i++) {
        UB[i]=15.0;
     }

//     printf("LOAD UB -->");
//     for (i=0;i<37;i++) printf("%lf ", UB[i]);
//     printf("\n");

}




void returnbounds( double *UB, double *LB ) {
    int n = 37; //number of parameters. Don't change unless you change also the mask and eventually the input file
    double par[] = {30, 29.9998, 17.9103, 19.3859, -0.14647, -0.16443, 0.01901, -0.41791, -0.12796, -0.00053, -0.07268, -0.02871, -0.00946, -0.39451, 0.01984, 0.00479, -0.13268, -0.01254, -0.07873, 0.04014, 0.64947, -0.01383, 0.53103, -1.90012, 0.33423, 0.01054, -0.00038, 0.07956, 0.0255, -0.13691, 0.02622, 0.0177, -0.33254, 11.655, 5, 5.42123, 5.14696};
    int i;
    double score = ggn(par, n);
    returnlowerbound(LB);
    returnupperbound(UB);
//    for (i=0;i<37;i++) {
//	printf("%lf,", LB[i]);
//    }
//    printf("\n");
}


// RUN B6
//  void *(*fitnessfunction)(double*, void *)
double fitnessfunctionB6(double *sol) {
      double score;
      int n,i; 
      double par[37];
      n=37;    
 
      for (i=0;i<37;i++) {
          par[i] =  sol[i];  
      }
      score = ggn(par, n);
      return  score;
}
                        
