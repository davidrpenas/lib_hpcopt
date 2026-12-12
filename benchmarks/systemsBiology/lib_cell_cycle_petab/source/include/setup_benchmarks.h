extern double *min_dom;
extern double *max_dom;
extern int id_problem;
extern int dim;



void setup_benchmark(int );

void evaluate(double *, double *, double *, double *);

void bound_pl1_(double *, double *, int *);

void bound_pl2_(double *, double *, int *);

void bound_pl3_(double *, double *, int *);

void bound_pl4_(double *, double *, int *);

void bound_pl5_(double *, double *, int *);
