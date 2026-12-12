#include <structure_paralleltestbed.h>

/* Builds exp->test.bench.sampling from the problem's box and <log_scale>;
   prints the banner and the fallback warning on rank 0.
   sampling_space.c. */
void hpcopt_setup_sampling_space(experiment_total *);

double calcSD(double , double *, int ) ;

double calctime(void*,double );

int returnseedcounter_(void *);

/* The seed one random stream starts from: derived from <seed> when the input
 * gave one (so the run repeats), `fallback` when it did not. `stream`
 * separates the MPI ranks, `restart` the successive re-seedings of one rank
 * -- which is what callcmaes_ uses to give each local search its own
 * reproducible stream. See common_solver_operations.c. */
long hpcopt_seed_for(experiment_total *, long, int, int);

void returnseed_(void *, double *);

void initrngrandomserial_(void *);

void initrngrandomparallel_(void *, int *);

void reinitrngrandomparallel_(void *, int *);

double getrngrandomserial_(void *);

double rgauss_(void *, double *, double *);

double rcauchy_(void *, double *, double *);

double sumvar(double *, int , int);

int allocate_QuickShort(double *, int , int, int);

double* reorderVector_QuickShort(double*, int, int, int);

void replaceWorst(double *, int, int,  double *, int);

void replaceWorstRecp(double *, int, int,  double *, int, double *, double *, int );

void replaceRandom(double *, int, int,  double *, int);

void returnBest(double *, int, int,  double *, int);

void returnBestTabuList(experiment_total , double *, int , int , double *, int , double *, double *, int );

void returnIndv(experiment_total, double *, int, int, double *, int, double *, double *, int );

void replaceIndv(experiment_total, double *, int, int, double *, int, double *, double *, int );

int extract_best_index(double *, int, int);

double calc_euclidean_distance(double *, double *, int , double *, double *);

void insert_matrix_tabu_list(double *, double *, int, int, int);

int allocatematrixdouble_(double *, int *, int *);

void setinfinity_(double*);

void setnan_(double*);

void reorder_best(double *, int , int );

int extract_worst_index(double *, int , int );

void setpoint(double *);

