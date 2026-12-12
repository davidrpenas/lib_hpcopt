/**
 * @file setup_benchmarks.c
 * @author David R. Penas
 * @brief File containing functions about the load for different benchmarks.
 * When users typical want to put their benchmarks, they should modify this
 * file.
 */

#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <benchmark_functions_SystemBiology.h>
#include <structure_paralleltestbed.h>
/**
 * @brief this the setup function where the usar.
 * @param exp experiment_total struct, the main struct of program.
 * @param idp parallel identification number.
 * @param first this variable is 1, when it is the first time that the program
 * enters in this function.
 * @return void function pointer of evaluation function of the selected.
 * benchmark.
 */

double *min_dom;
double *max_dom;
int id_problem=0;
int dim=0;


void setup_benchmark(int id) {
    
    // CONTROL ID 
    
    /// select a specific system biology problem:
    /// current_bench = 0 --> cell_cycle_petab_3_0_0
    /// current_bench = 1 --> cell_cycle_petab_3_0_1
    /// current_bench = 2 --> cell_cycle_petab_3_1_0
    /// current_bench = 3 --> cell_cycle_petab_3_2_0
    /// current_bench = 4 --> cell_cycle_petab_4_0_0
    load_benchmark_SystemBiology(id);
    id_problem = id;
    
}


void evaluate(double *solution, double *cost, double *grad, double *res) {
     
     // check bounds
     output_function *result =  evalSB_(solution);	
     *cost = result->value;
     //grad = result->gradient;
     //res =  result->R;
    free(result); 
}


/* The search boxes of the five PLANG problems, bound_pl1_ .. bound_pl5_
   (setup_benchmarks.h), are in setup_benchmarks_plang.c next to this file,
   which the Makefile compiles with the rest of src/. Like the PLANG model
   projects, that file is not in the public snapshot of this repository: PLANG
   problem definitions are not in this tree there. */
