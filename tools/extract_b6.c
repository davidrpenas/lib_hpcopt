#include <stdio.h>
#include <dlfcn.h>
#include <stdlib.h>

int main(void) {
    const char *so = "benchmarks/systemsBiology/biopredynbench-main/source/bin/libAMIGObench.so";
    void *h = dlopen(so, RTLD_NOW | RTLD_GLOBAL);
    if (!h) h = dlopen(so, RTLD_LAZY | RTLD_GLOBAL);
    if (!h) { fprintf(stderr, "dlopen: %s\n", dlerror()); return 1; }

    int  (*load)(int) = (int (*)(int)) dlsym(h, "load_benchmark_SystemBiology");
    void (*rb)(double *, double *) = (void (*)(double *, double *)) dlsym(h, "returnbounds");
    int  *dimp = (int *) dlsym(h, "dim");
    if (!rb) { fprintf(stderr, "no returnbounds symbol\n"); return 1; }

    if (load) load(8);            /* B6 */
    int d = 37;                   /* B6 parameter dimension (benchmark_functions_SystemBiology.c) */
    if (dimp && *dimp > 0) d = *dimp;

    double *ub = (double *) malloc(d * sizeof(double));
    double *lb = (double *) malloc(d * sizeof(double));
    rb(ub, lb);                   /* returnbounds(UB, LB) */

    printf("DIM=%d\n", d);
    printf("LB=");
    for (int i = 0; i < d; i++) printf("%.17g%s", lb[i], i < d - 1 ? "," : "");
    printf("\n");
    printf("UB=");
    for (int i = 0; i < d; i++) printf("%.17g%s", ub[i], i < d - 1 ? "," : "");
    printf("\n");
    return 0;
}
