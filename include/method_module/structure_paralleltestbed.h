/* 
 * File:   structure_paralleltestbed.h
 * Author: david
 *
 * Created on 30 May 2013, 13:13
 */

#ifndef STRUCTURE_PARALLELTESTBED_H
#define	STRUCTURE_PARALLELTESTBED_H

#ifdef	__cplusplus
extern "C" {
#endif
    
#include <bbobStructures.h> 
#ifdef AMIGO
	#include <AMIGO_problem.h> 
#endif
#include <gsl/gsl_rng.h>
#include <gsl/gsl_randist.h>
#include <time.h>

    
#ifdef	MPI2
    #include <dynamic_list.h>
    #include <mpi.h> 
#endif    
    
    typedef struct paramStruct ParamS;
    
    typedef struct {
        int *rigth;
        int num_r;
        int *left;
        int num_left;
        #ifdef MPI2
                MPI_Comm comunicator;
        #endif
    } topology_data;

    struct hpcopt_sampling_space;   /* src/method_module/sampling_space.c; opaque here */

    typedef struct {
        int current_bench;
        double *min_dom;
        double *max_dom;
        /* The box new points are drawn from, and the natural box the box
           checker compares against. Built by hpcopt_setup_sampling_space. */
        struct hpcopt_sampling_space *sampling;
        int idtype;
        int use_amigo;      
        int estime_init_cond;
        double *CL;
        double *CU;           
        int dim;
        const char* type;   
        double *BestSol;
	int openmp;
	double **X0;
	double *F0;
	int number_init_sol;
    } experiment_benchmark;
    
    typedef struct {
        double _F;
        double _CR;
        int _NP;
        int cache;
	int ls_counter;
	double ls_threshold;
        const char *mutation_strategy;
        const char *name; 
        const char *solver;   
        int num_proc;
    } experiment_method_DE;
    
    
    typedef struct {
        int weight;
        double tolc;
        double prob_bound;
        int nstuck_solution;
        int strategy;
        int inter_save;
    } user_options;
    
    typedef struct {
        int dim_ref;
        int dim_ref_global;
        int ndiverse;
        int initiate;
        int combination;
        int regenerate;
        char* delete1;
        int intens;
        double tolf;
        int diverse_criteria;
        double tolx;
        int n_stuck;
    } global_options; 
    
    typedef struct {
        int *texp;
        double *yexp;
        double k1;
        double k2;
        double k3;
        double k4;
    } extraparametters;
    
    typedef struct {
        int tol;
        int iterprint;
        int n1;
        int n2;
        double balance;
        char * solver;
        char * finish;
        char * local_solvers;   /* "a,b": the two roulette arms; "" when absent */
        int bestx;
        int merit_filter;
        int distance_filter;
        double thfactor;
        double maxdistfactor;
        int wait_maxdist_limit;
        int wait_th_limit;
        long evalmax;        
        extraparametters extrap;
    } local_options;

    typedef struct {
        int _NP;
        int cache;
	int ls_counter;
	double ls_threshold;
        const char *name;  
        user_options *uoptions;
        global_options *goptions;
        local_options *loptions;
        int num_proc;
        int asynchronous;
        char *eSSversion;
	double F_DE;
	double CR_DE;
        const char *mutation_strategy_DE;
    } experiment_method_ScatterSearch;  
    
    typedef struct {
        int instances;
        int init_point;
        experiment_benchmark bench;
        double   max_eval;
        double VTR;
        double VTR_default;
        double jf;
        int jfprint;
        double   repetitions;
        const char* type;   
        const char* namexml;   
        int _log;
        /* <log_search> 0/1, 0 when absent: 1 runs ScatterSearch/shade in the sampling
           space itself. Read by the setup only
           (hpcopt_setup_sampling_space), which records the variant in bench.sampling. */
        int log_search;
	char* output_path; 
        char* output_graph;
        char* output_gant_log;
        char* hyper_log;
        int output;        /* internal: are the CSVs/logs written at all */
        int detail_output; /* what the user asked for: keep them on disk */
        char *log_output;
        char *log_percentage;
        char *result_output;
        int verbose;
        int init_repetition;
        int local_search;
        int local_gradient;
        int output_stop;
        double maxtime;
        int n_run;
        int hdf5_output;
        int json_output;
        int no_logfile;    /* <logfile> 0: no per-rank logfile_id<N>. Stored inverted so a zeroed struct logs */
        long seed_user;    /* <seed> from the input; 0 means "no seed given" */
        int int_var;
        int bin_var;
        int neq;
        int ineq;
    } experiment_testbed; 
    
    typedef struct {
        int NPROC;
        int NPROC_OPENMP;
        int migration_size;
        int migration_freq_ite;    
        double max_time_ite;
        const char* type;
        const char* commu;
        const char* islandstrategy;
        const char* topology;
        const char* SelectionPolicy;
        const char* ReplacePolicy;
        int evals_threshold;
        int mult_num_sendSol;
        int minimum_num_sendSol;
		int reception_threshold;
        double max_time;
    }parallelization_strategy;
    
    
    
    typedef struct {
	int family_slave; /* (1) SS (2) DE (3) LS */
        char *nameMatlab;
        topology_data topology;
        int size_send_buffer;
        int send_id;
        int *st;
        int idp;
        int num_it;
        double max_time_ite;
        double max_time_ite_last;
        int NPROC;
        int tam;
        int NP;
        int NM;
        int st_sent;
        int stuckcond_lowVar;
        int stuckcount;
        int migra_asin_wait;
        int migration;
        int contadorMigra;
        int enterMigrat;
        int update;
        int max_eval_ite_last;
        double minvarcondition;
        double ftarget;
        long maxfunevals;
        double initTIME;
        int rep;
        int initpath;
        int iteration;
		int compute_costfunction;
		int compute_residual;
		int compute_jacobian;
		int compute_hessian;
		int compute_gradient;
#ifdef MPI2
        list l;
        MPI_Request *request_recept;
        MPI_Request *receptionrequestmaster; // recv in master
        MPI_Request *sendrequestmaster; // send to slave
        MPI_Request *receptionrequestslave;
        MPI_Request *sendrequestslave; 
        MPI_Request *adaptation_master_send;
        MPI_Request *adaptation_slave_send;
        MPI_Request *adaptation_master_recv;
        MPI_Request *adaptation_slave_recv;        
        int *adaptation_master_buffer_recv;
        double **adaptation_master_buffer_send;
        int *adaptation_slave_buffer_send;
        double *adaptation_slave_buffer_recv;
        double **receptionbuffermaster;
        double *receptionbufferslave; 
        double **sendbuffermaster;
        double *sendbufferslave;
        int *resetbuffer;
        long *masterlistrecp;
        double mastertime;
        double currentmastertime;
#endif  
        char *file; 
        long failevals;
		int dist_stopping_criteria;
		long inner_ls_evals;
        int ep_matlab;
        void *pFunc;
        void *pModule;
        void *gstate;
        int python_active;
    } execution_vars;
    
    
    typedef struct {
        int counter;
        int state_ls;
        double total_local;
        double sucess_local;
        int num_ls;
        int sucess_interval;
        double enter_value;
    } local_solver;
    
    typedef struct {
        double st1;
        double st2;
        double st3;
        double point1;
        int point_counter;
        double oldbest;
    }output_struct;
       
    typedef struct {
        experiment_testbed test;
        experiment_method_DE  *methodDE;
        experiment_method_ScatterSearch *methodScatterSearch;
        parallelization_strategy *par_st;
        local_solver *ls;
        output_struct *output;
		void *fp;
        ParamS *param;
        void *amigo;        
        execution_vars execution;
        const gsl_rng *random;
        double *seed;
        int contadorseed;
    }experiment_total;    
    
    typedef struct {
        double eval_avg; 
        double time_avg;
        double best_value_all;
        double restart;
        double value_avg;
        double porcenthits;
        int dim;
        int id;
    }result_values;
    
    
    typedef struct {
        long eval_value; 
        double time_value;
        double time_vtr_value;
        double iterations_value;
        double best_value; 
        double *bestx_value; 
        double totaltime;
        double paralleltime;
        double localsolvertime;        
    } result_solver;
    
	typedef struct {
		double   value;      /* f(theta)                           */
		double  *R;          /* residuals      (length size_r)     */
		double  *J;          /* Jacobian       (length size_j)     */
		double  *g;       /* gradient       (length size_grad)  */
		double  *hess;       /* GN Hessian     (length size_hess)  */
		int      size_r;     /* number of residuals                */
		int      size_j;     /* number of Jacobian elements        */
		int      size_grad;  /* number of gradient elements        */
		int      size_hess;  /* number of Hessian elements         */
	} output_function;


    typedef struct {
  	double *residual;
	int size_residual;
	double *penalty;
	int size_penalty;
    } outputmatlab;
  

void setcomputeopt_(void *, int ,int ,int ,int ,int );

void familyslave_(void *, int *);

void setoutputmatlabres_(void *, double *, int *);

void setoutputmatlabpen_(void *, double *, int *);
  
int create_expetiment_struct(char *file, experiment_total *exptotal, int NPROC, int id,  char *path, int init);

void init_result_data(result_solver *, int);
    
const char* getname(experiment_total *);
    
void updatenp_(void *, int *);    
    
void destroyexp(experiment_total *) ;

int is_asynchronous(experiment_total);

int is_parallel(experiment_total);    

int is_noise(experiment_total);  

void check_fun(experiment_total, int , int );

int chargedimension_(void *, int *);

int chargedimensionopenmp_(void *, int *);

void getbench_(void *, int *);

double gettotaltime_( result_solver *);

double getparalleltime_( result_solver *);

double getlocalsolvertime_(  result_solver *);

int getidp_(void *);

int ishete_(void *);

int iscoop_(void *);

void setiteration_(void *, int *);

void setnumit_(void *, int *);

int chargeproblemargs_(void *, int *, int *, int *, int *);

int chargeuseroptions_(void *, double *, int *, double *, double *,
        int *, int *, int *, int *, int *, int *);

int chargeglobaloptions_( void *, int *, int *, int *, int *, int *, 
        char* , int *, double * , int *, double * , int *);

int chargelocaloptions_( void *, int *, int *, int *, int *, double * ,
        char * , int *, int *, int *, double *,
        double *, int *, int *, char *, char *) ;

int chargeboundsnconst_(void *, double *, double *, int * , double *, double *, int *);


int chargebounds_(void *, double *, double *, int *);    

int number_benchmark(experiment_total *);

void saveinittime_(void *, double *);

double returninittime_(void *);
/* NaN, +/-infinity or the DBL_MAX sentinel: this evaluation produced no
   usable cost. The C half of evaluation_failed in common_functions.f90. */
int    hpcopt_evaluation_failed(double);
int    vtrreached_(void *, double *);

/* int* not long*: the Fortran argument is a 4-byte INTEGER. See the note on
   the definition in structure_paralleltestbed.c. */
void chargelsevalmax_( void *, int *);

int destroybenchmark(experiment_total *);

void setparallelsacessfieldsmaster_(void *, double *);

void setparallelsacessfieldsslaves_(void *,  double *, int *, int *);  

int getopenmpoption_(void *);

int returninitsol_(void *);

void loadinitpoints_(void *, double *, int *, double * );

void setdistcriteria_(void *, int *);

void getdistcriteria_(void *,  int *);

int getnumversion(experiment_total *);
/* The number of ranks of this run that actually evaluate the objective: NPROC,
   less the master on the methods whose rank 0 only migrates and adapts. It is
   what <maxevaluation> is divided by, in both of the places that spend it. See
   structure_paralleltestbed.c. */
int evaluating_processes(experiment_total *);

const char* getversioness(int  );
const char* gettopologyess(int );
const char* getlsess(experiment_total *);
#ifdef	__cplusplus
}
#endif

#endif	/* STRUCTURE_PARALLELTESTBED_H */





