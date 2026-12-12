/**
 * @file structure_paralleltestbed.c
 * @author David R. Penas
 * @brief File containing setter and getter for all fields of the main struct
 * experiment_total.
 */


#include <structure_paralleltestbed.h>
#include <configuration.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <float.h>
#include <def_errors.h>
#include <configuration.h>
#include <gsl/gsl_rng.h>
#include <gsl/gsl_randist.h>
#include <time.h>  

#ifdef MPI2
/* Declared in include/method_module/parallel_functions.h, which this file does
   not include: that header pulls in the whole MPI-only parallel interface and
   nothing else here needs it. destroy_topology frees the left/rigth vectors
   createtopology_ mallocs and NULLs both, so it is idempotent. */
int destroy_topology(topology_data *topology);
#endif
#include <string.h>
#include <sys/stat.h>
#include <sys/types.h>
#include "input_module.h"
#include "benchmark_functions_BBOB.h"
#include "benchmark_functions_SystemBiology.h"
#include "sampling_space.h"

/* solver, finish and delete travel to Fortran through char* out-parameters that
 * point at CHARACTER(kind=C_CHAR, len=20) buffers on the caller's stack --
 * sol2, fin2 and del2 in scattersearchfunctions.f90. They were filled with
 * sprintf("%s"), which writes strlen+1 bytes and checks nothing, so a name of
 * twenty characters or more ran off a Fortran stack frame.
 *
 * Nothing that long can be a solver this library knows, so it is refused by
 * name. Truncating instead would turn one unrecognised name into a different
 * unrecognised name and report the wrong one. */
#define HPCOPT_FORTRAN_STR 20
/* <local_solvers> is two names and a comma, so its Fortran buffer is longer
   (loptions%local_solvers, scattersearchtypes.f90). */
#define HPCOPT_FORTRAN_LIST_STR 64
static void hpcopt_copy_fortran_strn(char *dst, size_t cap, const char *src, const char *field)
{
    size_t n;

    if (dst == NULL) return;
    if (src == NULL) { dst[0] = '\0'; return; }
    n = strlen(src);
    if (n >= cap) {
        printf("\n*\tERROR[13]: <%s> is %lu characters, the limit is %lu: \"%s\"\n",
               field, (unsigned long) n, (unsigned long) cap - 1, src);
        perror(error13);
        exit(13);
    }
    memcpy(dst, src, n + 1);
}

static void hpcopt_copy_fortran_str(char *dst, const char *src, const char *field)
{
    hpcopt_copy_fortran_strn(dst, (size_t) HPCOPT_FORTRAN_STR, src, field);
}

/* Did this run actually reach the target it was given?
 *
 * fin == 3 cannot answer that on its own: a process sets it both when the VTR
 * is met and when a cooperating process signals that IT has finished, and the
 * closing banner reads the first meaning into both. */
/* The C half of evaluation_failed (common_functions.f90): NaN, +/-infinity
 * and the DBL_MAX the PEtab seam and the AMIGO layer report for a point they
 * could not evaluate. 1e300 is a finite cost and is NOT a failure.
 *
 * One predicate, two languages, and they must agree: a point the Fortran side
 * refuses to put in the reference set must not be the point the C side prints
 * as the answer. */
int hpcopt_evaluation_failed(double value)
{
    /* value != value is the NaN test; fabs covers -infinity, and >= closes the
       boundary at the DBL_MAX sentinel itself. */
    return (value != value) || (fabs(value) >= DBL_MAX);
}

int vtrreached_(void *exp_, double *best)
{
    experiment_total *exp1 = (experiment_total *) exp_;
    if (best == NULL) return 0;
    /* A run that evaluated nothing has not reached anything. Without this, an
       incumbent left at 0.0 by an empty reference set satisfied every positive
       <vtr> and the closing banner announced the target met -- on a run in
       which every single evaluation failed. */
    if (hpcopt_evaluation_failed(*best)) return 0;
    return (*best <= exp1[0].test.VTR) ? 1 : 0;
}

/* A TARGET THE START ALREADY MEETS. ScatterSearch and shade stop at their first
 * stopping check when the best value of the initial population is <= <vtr>
 * (check_stopping_criteria: fbest <= vtr is fin = 3), and the run then reports
 * the target reached having done next to nothing -- correctly, as far as the
 * code can tell, so nothing else says the input is wrong. It is when <vtr> is
 * not below every cost the problem can reach: a <vtr> of 0 (inputs/
 * TEMPLATE_CUSTOM*.xml and others) on a cost that can be negative -- a
 * Gaussian negative log-likelihood with estimated noise parameters,
 * PEtab_PL_v4_0_0, below 0 at its good points -- stops at the first negative
 * value. Said once per call, on stderr, right after the initial best is known
 * (scattersearch.f90, shade.f90); nothing about the run changes. */
static int s_vtr_met_at_start = 0;   /* this run's start already said it (vtrmetatend_) */

void vtrmetatstart_(void *exp_, double *best)
{
    experiment_total *exp1 = (experiment_total *) exp_;
    s_vtr_met_at_start = 0;
    if (exp1 == NULL || !vtrreached_(exp_, best)) return;
    s_vtr_met_at_start = 1;
    fprintf(stderr,
            "\n*** WARNING: the best value of the initial population already meets the target:\n"
            "    f = %.17g <= <vtr> = %.17g\n"
            "    The run stops at its first stopping check and reports the target reached.\n"
            "    <vtr> is a target, not a bound: set it below every cost the problem can reach\n"
            "    (-1e100 is the campaigns' 'no target'). A <vtr> of 0 stops a problem whose cost\n"
            "    can be negative (a log-likelihood with estimated noise parameters, such as\n"
            "    PEtab_PL_v4_0_0) at its first negative value.\n\n",
            *best, exp1->test.VTR);
    fflush(stderr);
}

/* AND A TARGET OF 0 OR MORE THAT A NEGATIVE COST MEETS LATER. The warning above
 * sees the initial population only. A cost that is positive there and negative
 * further on -- PEtab_PL_v4_0_0, whose initial population costs 1e4-1e10 and
 * whose good points are below 0 -- still ends a run with a <vtr> of 0 at its
 * first negative value, and the run reports the target reached as if it had
 * converged. Said at the end of a run that stopped on <vtr> (fin = 3), when
 * <vtr> >= 0 and the best is below 0 -- the sign, not the size, is what makes
 * it the input's mistake -- unless this run's start already said it;
 * nothing about the run changes. */
void vtrmetatend_(void *exp_, double *best, int *fin)
{
    experiment_total *exp1 = (experiment_total *) exp_;
    if (exp1 == NULL || best == NULL || fin == NULL || *fin != 3 || s_vtr_met_at_start) return;
    if (hpcopt_evaluation_failed(*best) || !(exp1->test.VTR >= 0.0) || !(*best < 0.0)) return;
    fprintf(stderr,
            "\n*** WARNING: the run stopped on its target with a NEGATIVE cost:\n"
            "    f = %.17g <= <vtr> = %.17g\n"
            "    A <vtr> of 0 or more is met by the first negative cost the run finds, so a\n"
            "    cost that can be negative (a log-likelihood with estimated noise parameters,\n"
            "    such as PEtab_PL_v4_0_0) ends the run there and reports the target reached.\n"
            "    <vtr> is a target, not a bound: set it below every cost the problem can reach\n"
            "    (-1e100 is the campaigns' 'no target').\n\n",
            *best, exp1->test.VTR);
    fflush(stderr);
}

void setcomputeopt_(void *exp_, int cosf,int res,int jac,int hess,int gr ){
	
	experiment_total *exp;

    exp = (experiment_total *) exp_;

	exp->execution.compute_costfunction=cosf;
	exp->execution.compute_residual=res;
	exp->execution.compute_jacobian=jac;
	exp->execution.compute_hessian=hess;
	exp->execution.compute_gradient=gr;
	
}


void setoutputmatlabres_(void *omt_, double *r, int *sizer){
     outputmatlab *omt;
     int i;

     omt = (outputmatlab *) omt_;
     omt->residual = (double *) malloc(*sizer*sizeof(double));
     omt->size_residual = *sizer;

     for (i=0;i<*sizer;i++) {
	omt->residual[i]=r[i];
     }
}


void setoutputmatlabpen_(void *omt_, double *pen, int *sizepen){
     outputmatlab *omt;
     int i;

     omt = (outputmatlab *) omt_;
     omt->penalty = (double *) malloc(*sizepen*sizeof(double));
     omt->size_penalty = *sizepen;

     for (i=0;i<*sizepen;i++) {
        omt->penalty[i]=pen[i];
     }
}


int returninitsol_( void *exp_ ){
    experiment_total *exp;

    exp = (experiment_total *) exp_;
    return  exp[0].test.bench.number_init_sol;
}

#ifdef AMIGO
int getuseamigo_(void * exp_) {
    experiment_total *exp; 

    exp = (experiment_total *) exp_;
    return exp->test.bench.use_amigo;
}
#endif

void setdistcriteria_(void *exp_, int *dist) {
    experiment_total *exp;

    exp = (experiment_total *) exp_;
    exp->execution.dist_stopping_criteria= *dist;    	
}

void getdistcriteria_(void *exp_,  int *dist) {
    experiment_total *exp;

    exp = (experiment_total *) exp_;
    *dist = exp->execution.dist_stopping_criteria;
}


void loadinitpoints_( void *exp_, double *point, int *pos, double *fx ){
    experiment_total *exp;
    int i;
    exp = (experiment_total *) exp_;

    for (i=0;i<exp[0].test.bench.dim;i++){
        point[i] = exp[0].test.bench.X0[*pos][i];
    }
    /* <log_search> 1: the input's <point> is natural and the method searches the
       sampling space, so it enters the method through N; its fx, when
       the input gives one, stays. Nothing happens in the natural variant. */
    if (hpcopt_sampling_search_log(exp[0].test.bench.sampling))
        hpcopt_sampling_natural_to_method(exp[0].test.bench.sampling, point, point);

    fx[*pos]=exp[0].test.bench.F0[*pos];
}



void returnboundscfortran_(void *exp_, double *XU, double *XL, int *nvar) {
    experiment_total *exp1;
    int i;
    exp1 = (experiment_total *) exp_;

    for (i=0;i<*nvar;i++) {
                XU[i] = exp1[0].test.bench.max_dom[i];
                XL[i] = exp1[0].test.bench.min_dom[i];
    }
}

void setvectorcfortran_(void *vector, double *in, int *nvar){
   double *aux;
   aux = (double *) vector;
   int i;

   for (i=0;i<*nvar;i++) {
          aux[i] = in[i];
   }


}


void returnvectorcfortran_(void *vector,double *out, int *nvar){
   double *aux;
   aux = (double *) vector;
   int i;

   for (i=0;i<*nvar;i++) {
          out[i] = aux[i];
   }
   

}


void sumfailevals_(void *exp_){
    experiment_total *exp;
    exp = (experiment_total *) exp_;    
    
    exp->execution.failevals = exp->execution.failevals + 1;

}

int returnfailevals_(void *exp_){
    experiment_total *exp;
    exp = (experiment_total *) exp_;    
    
    return exp->execution.failevals;

}

void familyslave_(void *exp1, int *option){
     experiment_total *exptotal;
     exptotal = (experiment_total *) exp1;
     exptotal->execution.family_slave = *option;
}


int create_expetiment_struct(char *file, experiment_total *exptotal, int NPROC, int id,  char *path, int init){
    int error, counter;
	exptotal->test.bench.max_dom = NULL;
	exptotal->test.bench.min_dom = NULL;
	exptotal->test.bench.sampling = NULL;
	exptotal->test.bench.CL = NULL;
	exptotal->test.bench.CU = NULL;
	exptotal->methodDE = NULL;
	exptotal->methodScatterSearch = NULL;
	exptotal->par_st = NULL;
	exptotal->param = NULL;
	exptotal->amigo = NULL;
	exptotal->ls = NULL;
	exptotal->output = NULL;
	exptotal->test.output_graph=NULL;
	(*exptotal).test.output_path=NULL;
	(*exptotal).test.log_output = NULL;
	(*exptotal).test.log_percentage = NULL;
	(*exptotal).test.output_gant_log = NULL;
	(*exptotal).test.result_output = NULL;


    exptotal->execution.idp = id;
    exptotal->execution.NPROC = NPROC; 
    exptotal->execution.file = (char *) calloc(300,sizeof(char));
    exptotal->execution.family_slave = 0;
    /* argv[1]. An unbounded strcpy into 300 bytes; a deeper tree is all it takes. */
    if (file == NULL || strlen(file) >= 300) {
        printf("\n*\tERROR[45]: input file path is too long (max %d characters)\n", 299);
        perror(error45);
        exit(45);
    }
    memcpy(exptotal->execution.file, file, strlen(file) + 1);

    exptotal->test.output_graph = (char *) calloc(1000, sizeof(char));
    /* argv[2], and a fixed 1000 bytes were copied out of it however short it
       was -- reading past the end of whatever the shell handed over. The buffer
       also has to survive the sprintf("%s_%d") retry below, so the limit leaves
       room for that suffix rather than filling it to the brim. */
    if (path == NULL || strlen(path) + 16 >= 1000) {
        printf("\n*\tERROR[45]: output directory path is too long (max %d characters)\n", 983);
        perror(error45);
        exit(45);
    }
    memcpy(exptotal->test.output_graph, path, strlen(path) + 1);

    exptotal->test.output_path = (char *) calloc(1000, sizeof(char));

     
    if (id == 0) {
      error = -1;
      counter = 0;
      if (init==1) {
        while (error == -1) {
            memcpy(exptotal->test.output_path,exptotal->test.output_graph,sizeof(char)*1000);
            error = mkdir( (const char *) exptotal->test.output_graph,0777);
            if ((error != -1)&&(error != 0)) {
                exit(EXIT_FAILURE);
            } else if (error == -1){
                counter++;
                sprintf(exptotal->test.output_graph, "%s_%d", path, counter);
	        memcpy(exptotal->test.output_path,exptotal->test.output_graph,sizeof(char)*1000);
            }
        }
      }
    }


#ifdef MPI2
    MPI_Bcast(exptotal->test.output_graph, 1000, MPI_CHAR, 0, MPI_COMM_WORLD);
    memcpy(exptotal->test.output_path, exptotal->test.output_graph, sizeof(char)*1000);
#endif
    int is_json = input_is_json(file);
    if ((is_json ? load_configuration_JSON(file, exptotal)
                 : load_configuration_XML(file, exptotal)) == 0 ) {
        if (id == 0)
        /* exit(0) told SLURM everything went fine after a parse failure: the
         * pipeline took the run as good and carried on. A configuration failure
         * has to show up in the exit code. */
            printf(" Error in load configuration\n\n");
        exit(1);
    }
    /* the parse is over: release the strings extract_element_uniq handed out */
    input_release_scratch();
        
    exptotal->execution.failevals = 0;
    exptotal->execution.initpath = 1;
    exptotal->execution.rep = NPROC + 10;
    exptotal->test.jfprint = 0;
    exptotal->ls = (local_solver *) malloc(sizeof (local_solver));
    exptotal->output = (output_struct *) malloc(sizeof (output_struct));
    exptotal->amigo=NULL;
	
	
	exptotal->execution.compute_costfunction=1;
	exptotal->execution.compute_residual=0;
	exptotal->execution.compute_jacobian=0;
	exptotal->execution.compute_hessian=0;
	exptotal->execution.compute_gradient=0;
	
	
	setcomputeopt_(exptotal, 1, 0, 0, 0, 0);

		
    return 1; 
}

void init_result_data(result_solver *result, int size) {
        // init result var
    int i;
    
        result->eval_value = 0;
        result->time_value = 0.0;
        result->time_vtr_value = 0.0;
        result->best_value = DBL_MAX;
        result->iterations_value = 0.0;
        result->totaltime = 0.0;
        result->paralleltime = 0.0;
        result->localsolvertime = 0.0;
        result->bestx_value = (double *) malloc(size * sizeof(double));
        
}


void destroy_result_data(result_solver *result) {
    free(result->bestx_value);
}
    



void updatenp_(void *exp_, int *dim_refset){
    experiment_total *exp;
    exp = (experiment_total *) exp_;
    
    exp->methodScatterSearch->_NP = *dim_refset;
    
}

const char* getname(experiment_total *exp) {
    const char *retchar;
    if (exp->methodDE != NULL) retchar = "Differential Evolution";
    else if (exp->methodScatterSearch != NULL) retchar = "ScatterSearch";
    else retchar= "algorithm";

    return retchar;

}

int getnumversion(experiment_total *exptotal){

    /* Two ways this used to be undefined behaviour:
     *  - methodScatterSearch is NULL whenever the <method> name did not match
     *    the input whitelist, and this dereferenced it (fixed at the source in
     *    input_module.c, kept here so no other caller can hit it);
     *  - the chain below had no final else, so an unrecognised eSSversion fell
     *    off the end of a non-void function and the caller read a garbage
     *    version number.
     * -1 means "unknown": callers compare against specific ids, so it simply
     * matches none of them. */
    if (exptotal == NULL ||
        exptotal->methodScatterSearch == NULL ||
        exptotal->methodScatterSearch->eSSversion == NULL) {
        return -1;
    }
    
    if (strcmp(exptotal->methodScatterSearch->eSSversion, "ScatterSearch") == 0) {
        return 0;
    }
    else if (strcmp(exptotal->methodScatterSearch->eSSversion, "CeSS") == 0) {
        return 1;
    }
    else if (strcmp(exptotal->methodScatterSearch->eSSversion, "aCeSS_dist") == 0) {
        return 2;
    }
    else if (strcmp(exptotal->methodScatterSearch->eSSversion, "saCeSS") == 0) {
        return 3;
    }
    else if (strcmp(exptotal->methodScatterSearch->eSSversion, "eSSm") == 0) {
        return 4;
    }
    else if (strcmp(exptotal->methodScatterSearch->eSSversion, "hyper") == 0) {
        return 5;
    }
    else if (strcmp(exptotal->methodScatterSearch->eSSversion, "saCDE") == 0) {
        return 6;
    }
    else if (strcmp(exptotal->methodScatterSearch->eSSversion, "shade") == 0) {
        return 7;
    }
    else if (strcmp(exptotal->methodScatterSearch->eSSversion, "coshade") == 0) {
        return 8;
    }

    fprintf(stderr, "WARNING: unknown eSS version \"%s\" in getnumversion.\n",
            exptotal->methodScatterSearch->eSSversion);
    return -1;
}

/* HOW MANY RANKS OF THIS RUN ACTUALLY EVALUATE THE OBJECTIVE.
 *
 * ONE MEANING FOR <maxevaluation>: the total number of REAL evaluations across
 * the ranks that make them. Both places that turn a per-rank count into a
 * run-wide one used to multiply by NPROC --
 * asynchronousstoppingcriteriaess_ (parallel_functions_cooperative_eSS.c) and
 * the global budget guard (ls_budget.c) -- and on the master/slave methods
 * that is wrong: saCeSS, hyper, saCDE and coshade run
 * asynchronous_master_acess on rank 0, which migrates, adapts and gathers and
 * never calls the objective. Counting it as an evaluating rank makes the
 * estimate NPROC/(NPROC-1) too large, so the run stops that much early: at 3
 * ranks a <maxevaluation> of 30000 was spent as 20000, and at 2 ranks as
 * 15000. Measured as an under-spend of 2-3x by the hotfix review.
 *
 * CeSS, aCeSS_dist, eSSm and the two sequential methods evaluate on every
 * rank, so for them this is NPROC and nothing changes.
 *
 * -1 from getnumversion ("unknown version") deliberately lands in the default:
 * an unknown method is assumed to evaluate everywhere, which over-counts the
 * budget rather than truncating a run. */
int evaluating_processes(experiment_total *exp) {
    int nproc, version;

    if (exp == NULL) return 1;
    nproc = (exp->execution.NPROC > 0) ? exp->execution.NPROC : 1;
    if (nproc < 2) return nproc;

    version = getnumversion(exp);
    /* 3 saCeSS, 5 hyper, 6 saCDE, 8 coshade: the four that call
       asynchronous_master_acess on rank 0. */
    if (version == 3 || version == 5 || version == 6 || version == 8)
        return nproc - 1;

    return nproc;
}

const char* getversioness(int i){
    const char *retchar;
    
    if (i==0) {
        retchar="sequential eSS";
    } 
    else if (i==1) {
        retchar="CeSS - COOPERATIVE eSS";
    }
    else if (i==2) {
        retchar="aCeSS_dist - ASYNCHONOUS COOPERATIVE eSS";        
    }
    else if (i==3) {
        retchar="saCeSS - SELF-ADAPTED ASYNCHONOUS COOPERATIVE eSS";                
    }
    else if (i==4) {
        /* "without communications" was wrong: essm.f90 calls
           createcooperativetopologyess, cooperativempitestess,
           asynchronousstoppingcriteriaess and cooperativebcastelement. What it
           does not do is migrate solutions. */
        retchar="eSSm - eSS with multiple configurations; shares the stopping signal, migrates no solutions";
    }   
    else if (i==5) {
	retchar="hypersearch";
    }
    else if (i==6) {
        retchar="saCDE - SELF-ADAPTED ASYNCHONOUS COOPERATIVE DE";
    }
    else if (i==7) {
        retchar="shade";
    }
    else if (i==8) {
        retchar="coshade";
    }
 
    
    return retchar;
}


const char * getlsess(experiment_total *exp){
    return exp->methodScatterSearch->loptions->solver;
}

const char* gettopologyess(int i){
    /* Assigned, not left to chance: ids 7 and 8 -- shade and coshade -- fell
       through every branch below and this was returned unassigned, so both
       methods printf'd %s over it on every start. A default also keeps the next
       method added from doing the same. */
    const char *retchar = "unknown topology";
    
        
    
        if (i==0) {
            retchar="no communications";
        } 
        else if (i==1) {
            retchar="master-slave";
        }
        else if (i==2) {
            retchar="ring topology, without master";        
        }
        else if (i==3) {
            retchar="mixture between master-slave and star topology";                
        }
        else if (i==4) {
            retchar="no communications";                
        }
        else if (i==5) {
            retchar="mixture between master-slave and star topology";
        } 
        else if (i==6) {
            retchar="mixture between master-slave and star topology";
        }
        else if (i==7) {
            retchar="no communications";
        }
        else if (i==8) {
            retchar="mixture between master-slave and star topology";
        }
  
    
    return retchar;
    
}

void destroyexp(experiment_total *exp) {
    const char *matlabproblem;

    matlabproblem="matlabproblem";
#ifdef MATLAB
     if (strcmp((*exp).test.bench.type, matlabproblem) == 0) {
#ifdef GNU
        __matlabproblem_MOD_closematlab(&exp->execution.ep_matlab);
#elif defined(INTEL)
        matlabproblem_mp_closematlab_(&exp->execution.ep_matlab);
#endif
    }     
#endif 

#ifdef MPI2
    /* THE LAST TOPOLOGY. createtopology_ now releases the previous pair before
       building a new one, which is what fixed the per-solve leak; the pair the
       final solve built is still live here, and destroyexp is the one place
       that runs after it. Safe on a run that never built one: experiment_total
       is calloc'd, so both pointers are NULL and this is a no-op. */
    destroy_topology(&exp->execution.topology);
#endif
    if (exp->test.bench.max_dom != NULL) {
        free(exp->test.bench.max_dom);
        exp->test.bench.max_dom = NULL;
    }
    if (exp->test.bench.min_dom != NULL) {
        free(exp->test.bench.min_dom);
        exp->test.bench.min_dom = NULL;
    }
    hpcopt_sampling_free(exp->test.bench.sampling);
    exp->test.bench.sampling = NULL;
    if ( exp->test.ineq > 0 ) { 
    	if (exp->test.bench.CL != NULL) {
    	    free(exp->test.bench.CL);
    	    exp->test.bench.CL = NULL;
    	}
    	if (exp->test.bench.CU != NULL) {
    	    free(exp->test.bench.CU);
    	    exp->test.bench.CU = NULL;
    	}
    }
    if (exp->methodDE != NULL) {
        free(exp->methodDE);
        exp->methodDE = NULL;
    }

    if (exp->methodScatterSearch != NULL) {
        free(exp->methodScatterSearch);
        exp->methodScatterSearch = NULL;
    }

    if (exp->par_st != NULL) {
        free(exp->par_st);
        exp->par_st = NULL;
    }
    if (exp->param != NULL) {
        free(exp->param);
        exp->param = NULL;
    }


    if ((*exp).ls != NULL) {
        free((*exp).ls);
        (*exp).ls = NULL;
    }


    if ((*exp).output != NULL) {
        free((*exp).output);
        (*exp).output = NULL;
    }
    if ((*exp).test.output_graph!=NULL) {
        free((*exp).test.output_graph);
        (*exp).test.output_graph=NULL;
    }


    if ((*exp).test.output_path!=NULL) {
        free((*exp).test.output_path);
        (*exp).test.output_path=NULL;
    }
    if ((*exp).test.log_output != NULL) {
        free((*exp).test.log_output);
        (*exp).test.log_output=NULL;
    }
    if ((*exp).test.log_percentage != NULL) {
        free((*exp).test.log_percentage);
        (*exp).test.log_percentage=NULL;
    }
    if ((*exp).test.output_gant_log != NULL) {
        free((*exp).test.output_gant_log);
        (*exp).test.output_gant_log=NULL;
    }
    if ((*exp).test.hyper_log != NULL) {
        free((*exp).test.hyper_log);
        (*exp).test.hyper_log=NULL;
    }
    if ((*exp).test.result_output != NULL) {
        free((*exp).test.result_output);
        (*exp).test.result_output=NULL;
    }


    
}


/* NOTHING IN THE TREE CALLS THIS. Checked with git grep: destroybenchmark,
   number_benchmark and check_fun below have no caller outside this file
   (and number_benchmark's only caller is this function). The NIST entries
   added to the two tables below are therefore documentation of the family's
   class and id range rather than a live guard -- the range that IS enforced
   is manage_options(4, id) in src/setup_benchmarks_HPC.c, on the path every
   run takes. They are added all the same: a table that knows about nine of
   the ten families is worse than no table, because the next reader cannot
   tell the missing entry from a deliberate one.

   number_benchmark returns 3 for nist/nist_suite, so this function does not
   reach destroyBBOB with a BBOB state that was never initialised. */
int destroybenchmark(experiment_total *exp){
    int benchmark;
    
    benchmark = number_benchmark(exp);
    
    if (benchmark == 0)
		destroyBBOB(exp);
//#ifdef AMIGO
//    if (benchmark == 1)
//    destroySystemBiology(exp);
//#endif
    return 1;
}

int is_asynchronous(experiment_total exp) {
    if (strcmp(exp.par_st->commu, "asynchronous") == 0) return 1;
    else return 0;
}

int is_parallel(experiment_total exp) {
    if (exp.par_st != NULL) return 1;
    else return 0;
}

int is_noise(experiment_total exp) {
    if (strcmp(exp.test.bench.type, "noiselessBBOB") == 0) return 0;
    else return 1;
}


int number_benchmark(experiment_total *exp) {
    char const *noiseBBOB;
    char const *noiselessBBOB;
    char const *system;
    char const *test;
    noiseBBOB = "noiseBBOB";
    noiselessBBOB = "noiselessBBOB";
    system = "systemBiology";
    test = "customized";

    /* Tested FIRST, and on purpose. The condition below is
       `strcmp(type, "customized")` with no `== 0`, so it is TRUE for every
       type that is not customized and returns 0 -- the BBOB class -- for all
       of them. That is a pre-existing defect in dead code and this task does
       not fix it; what it does is keep the new family out of it. */
    if (strcmp((*exp).test.bench.type, "nist") == 0 ||
        strcmp((*exp).test.bench.type, "nist_suite") == 0) {
        return 3;
    }

    if (strcmp((*exp).test.bench.type, test)) {
        return 0;
    } else if (strcmp((*exp).test.bench.type, system) == 0) {
        return 1;
    } else if (strcmp((*exp).test.bench.type, noiseBBOB) == 0 || strcmp((*exp).test.bench.type, noiselessBBOB) == 0) {
        return 2;
    }else {
        return -1;
    }

}

void check_fun(experiment_total exp, int current_bench, int noise_funcion) {
    char const *noiseBBOB;
    char const *noiselessBBOB;
    char const *systemAMIGO;
    char const *systemPETAB;
    char const *test;
    char const *LSGO;
    char const *nist;
    char const *nist_suite;
    
    noiseBBOB = "noiseBBOB";
    noiselessBBOB = "noiselessBBOB";
    systemAMIGO = "systemBiology_AMIGO";
    systemPETAB = "systemBiology_PETAB";
    test = "test";
    LSGO= "LSGO";
    nist = "nist";
    nist_suite = "nist_suite";


    if (strcmp(exp.test.bench.type, noiseBBOB) == 0 || strcmp(exp.test.bench.type, noiselessBBOB) == 0) {
        if (noise_funcion) {
            if (current_bench > 130) perror("ERROR FUNCTION");
            if (current_bench < 101) perror("ERROR FUNCTION");
        } else {
            if (current_bench > 1) perror("ERROR FUNCTION");
            if (current_bench < 24) perror("ERROR FUNCTION");
        }
    } else if (strcmp(exp.test.bench.type, systemAMIGO) == 0) {
        if (current_bench > 5) perror("ERROR FUNCTION");
        if (current_bench < 0) perror("ERROR FUNCTION");

    } else if (strcmp(exp.test.bench.type, systemPETAB) == 0) {
        if (current_bench > 5) perror("ERROR FUNCTION");
        if (current_bench < 0) perror("ERROR FUNCTION");

    } else if (strcmp(exp.test.bench.type, test) == 0) {

    } else if (strcmp(exp.test.bench.type, nist) == 0 ||
               strcmp(exp.test.bench.type, nist_suite) == 0) {
        /* The NIST StRD family has exactly 27 problems. The message is the
           numbered one rather than this file's "ERROR FUNCTION" through
           perror: perror appends strerror(errno) to a condition that has
           nothing to do with errno. */
        if ((current_bench < 1) || (current_bench > 27))
            fprintf(stderr, "%s\n", error50);
    } else if (strcmp(exp.test.bench.type, LSGO) == 0) {
        if (current_bench > 20) perror("ERROR FUNCTION");
        if (current_bench < 1) perror("ERROR FUNCTION");
    }    
}

int chargedimension_(void *exp1_, int *D) {
    experiment_total *exp1;
    exp1 = (experiment_total *) exp1_;
            
    *D = exp1[0].test.bench.dim;
    
    return 1;
}

int chargedimensionopenmp_(void *exp1_, int *D) {
    experiment_total *exp1;
    exp1 = (experiment_total *) exp1_;
    
    *D = exp1[0].test.bench.dim;
    
    return 1;
}



int chargeuseroptions_(void *exp_, double *maxtime, int *weight, double *tolc, double *prob_bound,
        int *nstuck_solution, int *strategy, int *inter_save, int *iterprint, int *plot, int *init_point) {
    experiment_total *exp;
    int i;

    exp = (experiment_total *) exp_;
    exp[0].test.output_stop = 0;  
    exp[0].test.jfprint = 0;
    if (exp[0].methodScatterSearch != NULL) {
          
        if (exp[0].methodScatterSearch->uoptions != NULL) {
                       
            *maxtime=exp[0].test.maxtime;
            *weight = exp[0].methodScatterSearch->uoptions->weight;
            *tolc = exp[0].methodScatterSearch->uoptions->tolc;
            *prob_bound = exp[0].methodScatterSearch->uoptions->prob_bound;
            *nstuck_solution = exp[0].methodScatterSearch->uoptions->nstuck_solution;
            *strategy = exp[0].methodScatterSearch->uoptions->strategy;
            *inter_save = exp[0].methodScatterSearch->uoptions->inter_save;
            *iterprint = exp[0].test.verbose;
            *plot = exp[0].test.output;
            *init_point=0;
            return 1;
        } else return 0;
    } else return 0;
    return 1;
}

int chargeglobaloptions_( void *exp_, int *dim_ref, int *ndiverse, int *initiate, int *combination, int *regenerate, 
        char* delete_, int *intens, double * tolf, int *diverse_criteria, double * tolx, int *n_stuck) {
    experiment_method_ScatterSearch *method;
    experiment_total *exp;
    const char *NULLchar;
    
    NULLchar = "\0";
    
    exp = (experiment_total *) exp_;
    method = exp[0].methodScatterSearch;
    if (method != NULL) {   
        if (method->goptions != NULL) {
            *dim_ref = method->goptions->dim_ref;
            *ndiverse = method->goptions->ndiverse;
            *initiate = method->goptions->initiate;
            *combination = method->goptions->combination;
            *regenerate = method->goptions->regenerate;
           
            /* The test was inverted. As written this ran only when <delete>
               was ABSENT, and then called strtok on the NULL it had just
               checked for -- which resumes whatever tokenisation ran last --
               and printed the result with %s. With <delete> given the block was
               skipped and delete_ was never written, leaving the Fortran buffer
               holding whatever was on its stack. Either way the value reaching
               Fortran was junk, and 'standard' is what every run has therefore
               effectively used; it is now written out loud. */
            if (method->goptions->delete1 != NULL) {
                method->goptions->delete1 = strtok(method->goptions->delete1, NULLchar);
                hpcopt_copy_fortran_str(delete_,
                    method->goptions->delete1 != NULL ? method->goptions->delete1 : "standard",
                    "delete");
            } else {
                hpcopt_copy_fortran_str(delete_, "standard", "delete");
            }
            *intens = method->goptions->intens; 
            *tolf = method->goptions->tolf;
            *diverse_criteria = method->goptions->diverse_criteria;
            *tolx = method->goptions->tolx;
            *n_stuck = method->goptions->n_stuck;
            return 1;
        } else return 0;
    } else return 0;
       
    return 1;     
}

/* WRITES INTO A 4-BYTE FIELD. localsolver.f90:23 passes
 * local_solver_vars%evals_per_iter, which is a plain INTEGER
 * (scattersearchtypes.f90:40), so `long *lsevals` made this store 8 bytes into
 * 4: the upper half landed on the next component, n_minimum.
 *
 * It happened to be harmless because build_aux_local_search sets n_minimum = 0
 * fourteen lines further down, and on a little-endian machine the stray write
 * put a 0 there anyway. That is luck, not correctness -- reordering those lines
 * or changing the type layout turns it into a real corruption, and it is an
 * out-of-bounds write either way.
 *
 * Same ABI mistake as the maxevals one fixed in d5832c7, except that one only
 * READ 4 bytes too many. A sweep of the 26 Fortran-callable C functions taking
 * a long* found this as the only remaining mismatch; every other call site
 * declares INTEGER(C_LONG).
 *
 * Returns void: Fortran invokes it with CALL, and the old `int` signature had
 * no return statement at all. */
void chargelsevalmax_( void *exp_, int *lsevals){
    experiment_total *exp;
    experiment_method_ScatterSearch *method;
    exp = (experiment_total *) exp_;

    if (exp[0].test.local_search == 1) {
        method = exp[0].methodScatterSearch;
        if (method != NULL) {
            *lsevals = (int) method->loptions->evalmax;
        }
    }
}


/* No threshold_local out-parameter. It was declared, never written, and read
   by the Fortran caller straight into opts1%localoptions%threshold_local --
   which therefore kept whatever create_new_opts had left there. There is no
   <threshold_local> element in the XML and no threshold_local field in
   local_options, so there is nothing here to write; the effective value is
   the one ssm_default installs. */
int chargelocaloptions_( void *exp_, int *tol, int *iterprint, int *n1, int *n2, double * balance,
        char * finish, int *bestx, int *merit_filter, int *distance_filter, double *thfactor,
        double *maxdistfactor, int *wait_maxdist_limit, int *wait_th_limit, char *solver,
        char *local_solvers) {
    experiment_method_ScatterSearch *method;
    experiment_total *exp;
    const char *NULLchar;
    NULLchar = "\0";
    
    exp = (experiment_total *) exp_;

    *balance=0.0;
    if (exp[0].test.local_search == 1) {
        method = exp[0].methodScatterSearch;
        if (method != NULL) {

            if (method->loptions != NULL) {

                * tol = method->loptions->tol;
                * iterprint = method->loptions->iterprint;
                * n1 = method->loptions->n1;
                * n2 = method->loptions->n2;
                * balance = method->loptions->balance;
                /* > -2, not > -1. What this guard answers is "is there a
                   <local_options> block to copy?", and input_module.c marks the
                   absence of one with n1 = -2 -- its only writer. -1 is what
                   <n1> default parses to, and it has to travel on: Fortran
                   resolves it to 1 in initlocaloptions, the same line that
                   resolves <n2> default to 10 (76ba010), which is where every
                   "default" this parser maps to -1 is resolved.
                   While -1 was read here as "no block", <n1> default returned 0,
                   problem_specifications turned that into
                   localoptions%empty = 1, and the solver name was not even
                   copied into the Fortran buffer: measured on the sequential
                   build, 2026-09-12, a shade run that asked for the default
                   cadence made 0 local searches. */
                if (*n1 > -2) {
                    if (method->loptions->solver != NULL) {
                        /* strtok on an EMPTY string returns NULL. An empty
                           <solver> is legal for coshade (the roulette draws the
                           pair), and storing that NULL back into loptions->solver
                           made every later solve of a suite die in the
                           strcmp(solver, "nl2sol") of solversinterface.c:
                           SIGSEGV at execute_Solver on solve 2 (found by the
                           phase-11 n_run > 1 evidence run). Keep the empty
                           string instead: strtok never modifies it. */
                        char *solver_tok = strtok(method->loptions->solver, NULLchar);
                        if (solver_tok != NULL) method->loptions->solver = solver_tok;
                        hpcopt_copy_fortran_str(solver, method->loptions->solver, "solver");
                        /* The roulette pair, canonical "a,b" from input_module.c
                           (or "" when the input has no <local_solvers>). */
                        hpcopt_copy_fortran_strn(local_solvers, (size_t) HPCOPT_FORTRAN_LIST_STR,
                                                 method->loptions->local_solvers, "local_solvers");
                    }
                    /* strtok was called on this before anything checked it for
                       NULL, same as <delete>: with no <finish> that resumes the
                       previous tokenisation instead of yielding nothing. And
                       the old `finish = ""` assigned to the local pointer, so
                       the Fortran buffer it was supposed to clear kept its
                       contents. */
                    if (method->loptions->finish != NULL) {
                        method->loptions->finish = strtok(method->loptions->finish, NULLchar);
                        hpcopt_copy_fortran_str(finish, method->loptions->finish, "finish");
                    } else {
                        hpcopt_copy_fortran_str(finish, "", "finish");
                    }
                    *bestx = method->loptions->bestx;
                    *merit_filter = method->loptions->merit_filter;
                    *distance_filter = method->loptions->distance_filter;
                    *thfactor = method->loptions->thfactor;
                    *maxdistfactor = method->loptions->maxdistfactor;
                    *wait_maxdist_limit = method->loptions->wait_maxdist_limit;
                    *wait_th_limit = method->loptions->wait_th_limit;
                    return 1;
                } else {
                    return 0;
                }
            } else return 0;
        } else return 0;
    } else return 0;
}


int chargeproblemargs_(void *exp_, int *ineq, int *int_var, int *bin_var, int *neq) {
    experiment_total *exp1;
    exp1 = (experiment_total *) exp_;
    *ineq = exp1[0].test.ineq;
    *neq = exp1[0].test.neq;
    *int_var = exp1[0].test.int_var;
    *bin_var = exp1[0].test.bin_var;  
    
    return 1;
}


int getopenmpoption_(void *exp_) {
    experiment_total *exp1;
    exp1 = (experiment_total *) exp_;

    return exp1->test.bench.openmp;
}

int chargeboundsnconst_(void *exp_, double *XU, double *XL, int *nvar , double *CU, double *CL, int *ineq) {
    experiment_total *exp1;
    const double *lo, *hi;
    int i;
    exp1 = (experiment_total *) exp_;
    
    /* THE METHOD'S BOX, which every method reads here (problem_specifications):
       the problem's [lb, ub], or with <log_search> 1 the sampling box the method
       then searches. The natural variant
       reads the very arrays it always read. */
    lo = exp1[0].test.bench.min_dom;
    hi = exp1[0].test.bench.max_dom;
    hpcopt_sampling_method_box(exp1[0].test.bench.sampling, &lo, &hi);
    for (i=0;i<*nvar;i++) {
                XU[i] = hi[i];
                XL[i] = lo[i];
    }

    if (exp1[0].test.bench.CU != NULL && (*ineq > 0)) {
        for (i = 0; i<*ineq; i++) {
            CU[i] = exp1[0].test.bench.CU[i];
        }
    }
    
    if (exp1[0].test.bench.CL != NULL && (*ineq> 0)) {
        for (i = 0; i<*ineq; i++) {
            CL[i] = exp1[0].test.bench.CL[i];
        }
    }

    return 1;
}


int chargebounds_(void *exp_, double *XU, double *XL, int *nvar) {
    experiment_total *exp1;
    const double *lo, *hi;
    int i;
    exp1 = (experiment_total *) exp_;
    
    /* The method's box, as in chargeboundsnconst_ above. */
    lo = exp1[0].test.bench.min_dom;
    hi = exp1[0].test.bench.max_dom;
    hpcopt_sampling_method_box(exp1[0].test.bench.sampling, &lo, &hi);
    for (i=0;i<*nvar;i++) {
                XU[i] = hi[i];
                XL[i] = lo[i];
    }
    
    return 1;
}



void getbench_(void *exp_, int *id) {
    experiment_total *exp1;
    exp1 = (experiment_total *) exp_;
    
    *id = exp1->test.bench.current_bench;
}

void setdblmax_(double *valor){
    *valor = DBL_MAX;
}

void setinfinity_(double *valor){
    *valor = INFINITY;
}

void setnan_(double *valor){
    *valor = NAN;
}


double gettotaltime_( result_solver *timestruct) {
    return timestruct->totaltime;
}


int ishete_(void *exp_) {
    experiment_total *exp1;
    exp1 = (experiment_total *) exp_;
    char *homo;
    char *hete;
    
    homo = "homo";
    hete = "hete";
    
            
    if (strcmp(exp1->par_st->islandstrategy,homo)==0) {
        return 0;
    }
    else if (strcmp(exp1->par_st->islandstrategy,hete)==0 ){
        return 1;
    } else return 0;
    
}



int iscoop_(void *exp_) {
    experiment_total *exp1;
    exp1 = (experiment_total *) exp_;
    char *coop;
    char *island;
    
    
    island="island";
    coop="cooperative";
            
    if (strcmp(exp1->par_st->type,island)==0) {
        return 0;
    }
    else if (strcmp(exp1->par_st->type,coop)==0 ){
        return 1;
    } else return 1;
    
}

double getparalleltime_( result_solver *timestruct) {
    return timestruct->paralleltime;
}

double getlocalsolvertime_( result_solver *timestruct) {
    return timestruct->localsolvertime;
    
}



void settotaltime_(result_solver *timestruct, double *time){
    timestruct->totaltime = timestruct->totaltime + *time;
}

void setparalleltime_(result_solver *timestruct, double *time){
    timestruct->paralleltime = timestruct->paralleltime + *time;
}

void setlocalsolvertime_(result_solver *timestruct, double *time){
    timestruct->localsolvertime = timestruct->localsolvertime + *time;
}


void setiteration_(void *exp_, int *ite) {
    experiment_total *exp1;
    exp1 = (experiment_total *) exp_;
    
    exp1->execution.iteration = *ite;
    
}


void setnumit_(void *exp_, int *ite) {
    experiment_total *exp1;
    exp1 = (experiment_total *) exp_;
    
    exp1->execution.num_it = *ite;
    
}



int getidp_(void *exp_) {
    experiment_total *exp1;
    exp1 = (experiment_total *) exp_;
    
    
    return exp1->execution.idp;
}

void saveinittime_(void *exp_, double *starttime) {
    experiment_total *exp1;
    exp1 = (experiment_total *) exp_;
    
    exp1->execution.initTIME = *starttime;
}


double returninittime_(void *exp_) {
    experiment_total *exp1;
    exp1 = (experiment_total *) exp_;
    
    return exp1->execution.initTIME;
}

#ifdef AMIGO
void setamigolocalevals_(void *exp_, int *levals)  {
    experiment_total *exp1;
    exp1 = (experiment_total *) exp_;
    AMIGO_problem *amigo;
	
	amigo = (AMIGO_problem *) exp1->amigo;
    amigo->local_max_evals = *levals;
}
#endif

void setparallelsacessfieldsmaster_(void *exp_, double *rth )  {
    experiment_total *exp1;
    exp1 = (experiment_total *) exp_;

    if ( exp1->par_st->reception_threshold > 0 )
    	*rth = 0.01;
    else
	*rth = 0.0;
}

void setparallelsacessfieldsslaves_(void *exp_,  double *eth, int *numsend, int *minsend)  {
    experiment_total *exp1;
    exp1 = (experiment_total *) exp_;

    *eth = (double) exp1->par_st->evals_threshold;
    *numsend = exp1->par_st->mult_num_sendSol;
    *minsend = exp1->par_st->minimum_num_sendSol;

}

void setinf_(double *value){
	*value = INFINITY;
}

void setminf_(double *value) {
	*value=-INFINITY;
}

