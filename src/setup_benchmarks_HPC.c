/**
 * @file setup_benchmarks.c
 * @author David R. Penas
 * @brief File containing functions about the load for different benchmarks.
 * When users typical want to put their benchmarks, they should modify this
 * file.
 */
#include <stdio.h>
#include <configuration.h>
#include <string.h>
#include <stdlib.h>
#include <structure_paralleltestbed.h>
#include <input_module.h>
#include <output.h>
#include <benchmark_amigo_dl.h>
	#include <benchmark_cellcycle_petab_dl.h>
#include <python_interface.h>
#include <benchmark_functions_BBOB.h>
#include <example.h>
#include <example_minlp.h>
#include "nist_bench.h"
/* For nist_c_num_problems(): the number of problems in the family is the
   family's fact, not a literal repeated here. -I benchmarks/nist/include is
   already on INC for every C object (Makefile, NIST block). */
#include "nist/nist_capi.h"
#include "common_solver_operations.h"
#include <evaluationinterface.h>
#include <shade_np0.h>
/* Included for the prototype, which until now this file never saw: the
   definition below and the declaration main_file.c compiles against were free
   to drift apart, and a suite_desc argument that one side passes and the other
   does not read is exactly the kind of drift that links cleanly. */
#include <setup_benchmarks_HPC.h>
#ifdef MATLAB
#include <examplematlab.h>
#endif	
#include <def_errors.h>
#include <unistd.h>

#ifdef MPI2
        #include <mpi.h> 
#endif

#ifdef OPENMP
        #include <omp.h>
#endif

#define MINNUMSB 0
#define MAXNUMSB 1000
#include <structure_paralleltestbed.h>

typedef void*(*function)(double*,void*);


/**
 * @brief this is a control function: check if exist the id range for type of 
 * benchmark selected.
 * @param id type of the benchmark.
 * @param i id of the benchmark selected.
 * @param solver name of the selected solver.
 * @return void function pointer of evaluation function of the selected 
 * benchmark.
 */
int is_bbob_suite(const char *type) {
    return (strcmp(type, "noiselessBBOB_suite") == 0 ||
            strcmp(type, "noiseBBOB_suite") == 0);
}
int bbob_suite_f_start(const char *type) {
    return (strcmp(type, "noiseBBOB_suite") == 0) ? 101 : 1;
}
int bbob_suite_f_end(const char *type) {
    return (strcmp(type, "noiseBBOB_suite") == 0) ? 130 : 24;
}
void bbob_suite_next_function(experiment_total *exp, int f) {
    /* WHICH FUNCTION IS LOADED, and not just which one the run started on.
       Every per-solve summary line of a BBOB sweep came out labelled f-101
       (task 6.2, finding 4): printresults_end and noevaluablepointabort_ take
       the label from test.bench.current_bench, this is the only place a sweep
       moves between functions, and it never touched that field -- so the label
       stayed frozen at the id setup_benchmark_hpc wrote once, while the fbest,
       the ftarget and the numevals on the same line were the right ones. The
       NIST sweep has always assigned it (setup_nist_benchmark, benchmarks/nist/
       nist_bench.c:336); this is the same assignment for BBOB.
       BEFORE updateFunctionsBBOB, so that anything reached from there reads
       the id of the function being loaded and not of the one being left. */
    exp->test.bench.current_bench = f;
    updateFunctionsBBOB(exp, f, 1);
    exp->test.VTR_default = fgeneric_ftarget_tol(1e-8);
    exp->test.VTR = exp->test.VTR_default;
}

/* The one place that turns "this is a BBOB suite" into the four numbers the
   generic loop needs. Both BBOB suite branches below call it, so the ranges
   are still the two functions above and nowhere else. */
static void bbob_fill_suite(experiment_total *exp, suite_desc *suite) {
    const char *type = exp->test.bench.type;

    if ((suite == NULL) || !is_bbob_suite(type)) return;
    suite->start      = bbob_suite_f_start(type);
    suite->end        = bbob_suite_f_end(type);
    /* p1..p30 for the noisy suite, whose ids are 101..130. */
    suite->dir_offset = (strcmp(type, "noiseBBOB_suite") == 0) ? 100 : 0;
    suite->label      = "BBOB";
    suite->next       = bbob_suite_next_function;
}

void manage_options(int id, int i){
    
    if (id==1){
        if ((i<MINNUMSB)||(i>MAXNUMSB)) {
            perror(error14);
            exit(14);
        }
        
        
    }
    else if (id==2) {
        if ((i<1)||(i>24)) {
            perror(error15);
            exit(15);            
        }
    }
    else if (id==3) {
        if ((i<101)||(i>130)) {
            perror(error16);
            exit(16);            
        }        
    }
    
    /* NIST StRD: 27 problems, ids 1..27. fprintf and not perror, for the
       reason spelled out next to error48 in include/error/def_errors.h --
       nothing here comes from a failed libc call, so the strerror(errno)
       that perror appends is whatever an unrelated call left behind. */
    else if (id==4) {
        if ((i<1)||(i>27)) {
            printf("\n*\tERROR[50]: NIST id %d is outside 1..27.\n", i);
            fprintf(stderr, "%s\n", error50);
            exit(50);
        }
    }
/*    if ((id==2)||(id==3)){
        if (strcmp(solver,"n2sol")==0) {
            perror(error11);
            exit(11);
        }
    }
*/

}



/**
 * @brief this the setup function where the usar.
 * @param exp experiment_total struct, the main struct of program.
 * @param idp parallel identification number.
 * @param first this variable is 1, when it is the first time that the program
 * enters in this function.
 * @return void function pointer of evaluation function of the selected.
 * benchmark.
 */
function  setup_benchmark_hpc(experiment_total *exp, int idp, int *first, suite_desc *suite) {
    const char *namealg, *custom, *noiseBBOB, *noiselessBBOB, *systemsBiology_AMIGO, *systemsBiology_PETAB, *matlabPE, *matlabNLP, *matlabMINLP, *VEP;
    const char *nist, *nist_suite;
    char *name;
    function func;
    int optionmatlab;

    /* CLEARED FIRST, FILLED BY THE FAMILY THAT HAS A SWEEP. Every family that
       is a single problem therefore answers "no sweep" by saying nothing, and
       the answer is this call's, not whatever the caller had in the struct. */
    if (suite != NULL) {
        suite->start      = 0;
        suite->end        = 0;
        suite->dir_offset = 0;
        suite->label      = NULL;
        suite->next       = NULL;
    }

    systemsBiology_AMIGO="systemBiology_AMIGO";
    systemsBiology_PETAB="systemBiology_PETAB";

    custom="customized";
    noiselessBBOB="noiselessBBOB";
    noiseBBOB="noiseBBOB";
    matlabPE    = "matlabPE";
    matlabNLP   = "matlabNLP";
    matlabMINLP = "matlabMINLP";
    VEP = "pythonNLP";
    nist = "nist";
    nist_suite = "nist_suite";

    /* HPCOPT_CHECK_BOX is read HERE, once per process and before any OpenMP
       region; hpcopt_box_check_enabled would otherwise read it on the first
       evaluation, which can be inside one -- a benign race, but a race. The
       sampling space reads its own half in hpcopt_setup_sampling_space. */
    hpcopt_box_check_refresh();
    /* HPCOPT_SHADE_NP0 (experimental), once per process, before any OpenMP
       region; an invalid value for shade ends the run here, ERROR[68]. */
    hpcopt_shade_np0_refresh(exp);

    name = (char *) calloc(500,sizeof(char));
    namealg = getname(exp);
   
    /// CUSTOMIZED BENCHMARK
    if (strcmp((*exp).test.bench.type, custom) == 0) {
        hpcopt_setup_sampling_space(exp);
        /* <id> picks which shipped customized problem is meant. Every
         * customized input used to get examplefunction whatever its <id> was,
         * so inputs/TEMPLATE_MINLP_CONSTRAINTS_EXAMPLE.xml -- four variables,
         * three of them integer, declared optimum -40.9575 -- was being
         * optimised against example.c, a continuous problem of dimension 6
         * whose objective is -x(4) and whose constraints read x(5) and x(6)
         * past the end of a four-variable point. Its best possible value
         * inside the template's box is exactly -10, which is what the phase-2
         * smoke measured. 0 keeps the previous behaviour for every existing
         * input; 1 is the MINLP example (benchmarks/customized/example_minlp.c). */
        if ((*exp).test.bench.current_bench == 1) {
            func = examplefunctionminlp;
            name = "user benchmarks (MINLP example)";
        } else {
            func = examplefunction;
            name = "user benchmarks";
        }
        (*exp).test.VTR_default=(*exp).test.VTR;
        (*exp).test.bench.openmp=1;
    }    
    /// SYSTEM BIOLOGY PROBLEMS
    else if (strcmp((*exp).test.bench.type, systemsBiology_AMIGO) == 0) {
        const char *so_path =
            "benchmarks/systemsBiology/biopredynbench-main/source/bin/libAMIGObench.so";
        if (amigo_dl_open(so_path) != 0) {
            fprintf(stderr, "[AMIGO] Cannot open %s\n", so_path);
            exit(1);
        }
        manage_options(1, exp->test.bench.current_bench);
        amigo_dl_load(exp->test.bench.current_bench);
        exp->test.bench.dim = amigo_dl_get_dim();
        if (exp->test.bench.current_bench == 8) {
            printf("B6 is not compatible with openMP\n");
            (*exp).test.bench.openmp = 0;
        } else {
            (*exp).test.bench.openmp = 1;
        }
        hpcopt_setup_sampling_space(exp);
        func = amigo_dl_get_eval_fn();
        name = (char *) amigo_dl_get_name(exp->test.bench.current_bench);
        (*exp).test.VTR_default = (*exp).test.VTR;
    }
    /// BBOB NOISELESS BENCHMARKS
    else if (strcmp((*exp).test.bench.type, noiselessBBOB) == 0) {
        manage_options(2,exp->test.bench.current_bench);
        initializeBBOB(exp, namealg);
        updateFunctionsBBOB(exp, exp->test.bench.current_bench, 1);
        hpcopt_setup_sampling_space(exp);
        func = fgeneric_noiseless; 
        (*exp).test.bench.openmp=0;
 
        sprintf(name,"bbob noiseless benchmark ID=%d\n", exp->test.bench.current_bench);
        (*exp).test.VTR_default = fgeneric_ftarget_tol(1e-8);
    }    
    /// BBOB NOISE BENCHMARKS    
    else if (strcmp((*exp).test.bench.type, noiseBBOB) == 0) {
        manage_options(3,exp->test.bench.current_bench);
        initializeBBOB(exp, namealg);
        updateFunctionsBBOB(exp, exp->test.bench.current_bench, 1);
        hpcopt_setup_sampling_space(exp);
        func = fgeneric_noise; 
        (*exp).test.bench.openmp=0;
        
        sprintf(name,"bbob noise benchmark ID=%d\n", exp->test.bench.current_bench);
        (*exp).test.VTR_default = fgeneric_ftarget_tol(1e-8);
    }
#ifdef MATLAB
    // MATLAB PROBLEM
    else if ((strcmp((*exp).test.bench.type, matlabMINLP) == 0) || (strcmp((*exp).test.bench.type, matlabPE ) == 0) || (strcmp((*exp).test.bench.type, matlabNLP ) == 0)) {
#ifdef GNU
        hpcopt_setup_sampling_space(exp);
        func = examplefunctionmatlab;
        if ( strcmp((*exp).test.bench.type, matlabMINLP) == 0) {
		name = "matlab MINLP problem";
		optionmatlab = 2;
        } else if ( strcmp((*exp).test.bench.type, matlabNLP) == 0) {
		name = "matlab NLP problem";
		optionmatlab = 1;
	} else {
		name = "matlab PE problem";
		optionmatlab = 0;
        }
        (*exp).test.VTR_default=(*exp).test.VTR;
        (*exp).test.bench.openmp=1;

#ifdef GNU
        __matlabproblem_MOD_openmatlab(&exp->execution.ep_matlab, &optionmatlab);
#elif defined(INTEL)
        matlabproblem_mp_openmatlab_(&exp->execution.ep_matlab, &optionmatlab);
#endif
    	
#else
	perror(error43);	
#endif
    }
#endif
    else if (strcmp((*exp).test.bench.type, systemsBiology_PETAB) == 0) {
        const char *so_path =
            "benchmarks/systemsBiology/lib_cell_cycle_petab/source/bin"
            "/lib_cell_cycle_petab_bench.so";
        if (petab_dl_open(so_path) != 0) {
            fprintf(stderr, "[PETAB] Cannot open %s\n", so_path);
            exit(1);
        }
        char saved_cwd_[4096];
        getcwd(saved_cwd_, sizeof(saved_cwd_));
        chdir("benchmarks/systemsBiology/lib_cell_cycle_petab");
        petab_dl_load(exp->test.bench.current_bench);
        chdir(saved_cwd_);
        exp->test.bench.dim = petab_dl_get_dim();
        hpcopt_setup_sampling_space(exp);
        func = petab_dl_get_eval_fn();
        name = (char *) petab_dl_get_name();
        (*exp).test.VTR_default = petab_dl_get_vtr();
        (*exp).test.bench.openmp = 0;
    }
    else if (strcmp((*exp).test.bench.type, VEP) == 0) {
        hpcopt_setup_sampling_space(exp);
        name = "python cost function NLP problem";
        (*exp).test.VTR_default = (*exp).test.VTR;
        (*exp).test.bench.openmp = 0;

        const char *name_file = NULL;
        if (exp->test.bench.current_bench == 1) name_file = "P1_ForwardSimulation_VEPmodel_Sourcelevel";
        if (exp->test.bench.current_bench == 2) name_file = "P2_ForwardSimulation_VEPmodel_Sensorlevel";
        if (exp->test.bench.current_bench == 3) name_file = "P3_ForwardSimulation_VEPmodel_Sourcelevel_nopropagation";
        if (exp->test.bench.current_bench == 4) name_file = "P4_ForwardSimulation_VEPmodel_Sensorlevel_nopropagation";
        if (exp->test.bench.current_bench == 5) name_file = "P4_ForwardSimulation_VEPmodel_stochastic_estimateTau_Sensorlevel";
        if (exp->test.bench.current_bench == 6) name_file = "P5_ForwardSimulation_VEPmodel_Sourcelevel_SDE_stiff_withpropagation";
        if (exp->test.bench.current_bench == 7) name_file = "P6_ForwardSimulation_VEPmodel_Sensorlevel_SDE_stiff_withpropagation";
        if (exp->test.bench.current_bench == 8) name_file = "P6_ForwardSimulation_VEPmodel_Sensorlevel_SDE_stiff_withpropagation_100sim";
        const char *string2 = "cost_function";

        init_python(name_file, string2, exp);
        func = call_to_obj_function_python;
        exp->execution.python_active = 1;
    }
    /// BBOB NOISELESS SUITE
    else if (strcmp((*exp).test.bench.type, "noiselessBBOB_suite") == 0) {
        manage_options(2, 1);
        initializeBBOB(exp, namealg);
        updateFunctionsBBOB(exp, 1, 1);
        (*exp).test.VTR_default = fgeneric_ftarget_tol(1e-8);
        (*exp).test.VTR = (*exp).test.VTR_default;
        hpcopt_setup_sampling_space(exp);
        func = fgeneric_noiseless;
        (*exp).test.bench.openmp = 0;
        (*exp).test.bench.current_bench = 1;
        bbob_fill_suite(exp, suite);
        sprintf(name, "noiselessBBOB suite (24 functions, dim=%d)", exp->test.bench.dim);
    }
    /// BBOB NOISY SUITE
    else if (strcmp((*exp).test.bench.type, "noiseBBOB_suite") == 0) {
        manage_options(3, 101);
        initializeBBOB(exp, namealg);
        updateFunctionsBBOB(exp, 101, 1);
        (*exp).test.VTR_default = fgeneric_ftarget_tol(1e-8);
        (*exp).test.VTR = (*exp).test.VTR_default;
        hpcopt_setup_sampling_space(exp);
        func = fgeneric_noise;
        (*exp).test.bench.openmp = 0;
        (*exp).test.bench.current_bench = 101;
        bbob_fill_suite(exp, suite);
        sprintf(name, "noiseBBOB suite (30 functions, dim=%d)", exp->test.bench.dim);
    }
    /// NIST StRD NONLINEAR REGRESSION -- ONE PROBLEM
    else if (strcmp((*exp).test.bench.type, nist) == 0) {
        manage_options(4, exp->test.bench.current_bench);
        /* THE SETUP OVERRIDES THE INPUT FILE, and it has to: dim, the box
           and the two start points are properties of the certified problem,
           not configuration. It also builds the sampling space itself
           (hpcopt_setup_sampling_space): the space is sized by the dimension,
           and the dimension is not known until the id has been resolved here.
           That is why there is no setup call in this branch, unlike every
           branch above. */
        /* *first, not 1: the OpenMP build calls setup_benchmark_hpc once per
           experiment_total copy and only the first of them should print the
           problem banner -- the same flag, and the same reason, as the
           bechmark_message call at the end of this function. */
        setup_nist_benchmark(exp, exp->test.bench.current_bench, *first);
        func = nistfunction;
        sprintf(name, "NIST StRD problem ID=%d", exp->test.bench.current_bench);
    }
    /// NIST StRD NONLINEAR REGRESSION -- THE 27-PROBLEM SUITE
    /* The run starts on id 1; nist_suite_next_function (benchmarks/nist/
       nist_bench.c) moves it on, rebuilding everything the dimension sizes --
       it changes from 2 to 9 across the family, which is why the loop re-sizes
       the result struct after every next. */
    else if (strcmp((*exp).test.bench.type, nist_suite) == 0) {
        manage_options(4, 1);
        setup_nist_benchmark(exp, 1, *first);
        func = nistfunction;
        if (suite != NULL) {
            suite->start      = 1;
            suite->end        = nist_c_num_problems();
            suite->dir_offset = 0;   /* the ids are already 1..27 */
            suite->label      = "NIST";
            suite->next       = nist_suite_next_function;
        }
        sprintf(name, "NIST StRD suite (%d problems, starting at ID=1)",
                nist_c_num_problems());
    }
    else {
        perror(error10);
        exit(10);
    }
   

    if ((idp == 0)&&(*first==1)) {
        bechmark_message(exp,name );
        *first=0;
    }
    /// to order the printf messages
    
    return func;
}




