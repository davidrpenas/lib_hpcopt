#include "parpe_benchmarks.h"
#include <float.h>

char *output_h5 = "";

char *string_h5;
char* return_benchmark ;
int parpe_type ;
double parpe_VTR_default ;
double parpe_jf ;

/* parpe_VTR_default_PL_*: each variant's default target, what lib_hpcopt
 * reports as VTR_default (petab_dl_get_vtr: the banner, results.h5 and
 * results.json -- never a stopping target, <vtr> is mandatory in every input).
 * It was -DBL_MIN, which is the smallest POSITIVE double negated, i.e. -2e-308:
 * a default target of 0 to every reader, and a negative log-likelihood
 * (PEtab_PL_v4_0_0, which estimates its noise parameters) is below 0 at its
 * good points. "No default target" is -DBL_MAX. */

#ifdef PEtab_PL_v3_0_0
         const char *string_h5_PL_v3_0_0 = "./source/benchmarks/systemsBiology/parPE/parpe_PEtab_PL_v3_0_0/PEtab_PL_v3_0_0.h5";
         const char *return_benchmark_PL_v3_0_0 = "PEtab_PL_v3_0_0";
         const int parpe_type_PL_v3_0_0 = 1;
         const double parpe_VTR_default_PL_v3_0_0 = -DBL_MAX;
         const double parpe_jf_PL_v3_0_0 =   -DBL_MIN;
#endif

#ifdef PEtab_PL_v3_0_1
         const char *string_h5_PL_v3_0_1 = "./source/benchmarks/systemsBiology/parPE/parpe_PEtab_PL_v3_0_1/PEtab_PL_v3_0_1.h5";
	 const char *return_benchmark_PL_v3_0_1 = "PEtab_PL_v3_0_1";
	 const int parpe_type_PL_v3_0_1 = 2;
	 const double parpe_VTR_default_PL_v3_0_1 = -DBL_MAX;
	 const double parpe_jf_PL_v3_0_1 =   -DBL_MIN;
#endif

#ifdef PEtab_PL_v3_1_0
         const char *string_h5_PL_v3_1_0 = "./source/benchmarks/systemsBiology/parPE/parpe_PEtab_PL_v3_1_0/PEtab_PL_v3_1_0.h5";
         const char *return_benchmark_PL_v3_1_0 = "PEtab_PL_v3_1_0";
	 const int parpe_type_PL_v3_1_0 = 3;
         const double parpe_VTR_default_PL_v3_1_0 = -DBL_MAX;
         const double parpe_jf_PL_v3_1_0 =   -DBL_MIN;
#endif

#ifdef PEtab_PL_v3_2_0
         const char *string_h5_PL_v3_2_0 = "./source/benchmarks/systemsBiology/parPE/parpe_PEtab_PL_v3_2_0/PEtab_PL_v3_2_0.h5";
         const char *return_benchmark_PL_v3_2_0 = "PEtab_PL_v3_2_0";
         const int parpe_type_PL_v3_2_0 = 4;
         const double parpe_VTR_default_PL_v3_2_0 = -DBL_MAX;
         const double parpe_jf_PL_v3_2_0 =   -DBL_MIN;
#endif

#ifdef PEtab_PL_v4_0_0
         const char *string_h5_PL_v4_0_0 = "./source/benchmarks/systemsBiology/parPE/parpe_PEtab_PL_v4_0_0_estimate_noise/PEtab_PL_v4_0_0_estimate_noise.h5";
         const char *return_benchmark_PL_v4_0_0 = "PEtab_PL_v4_0_0";
         const int parpe_type_PL_v4_0_0 = 5;
         const double parpe_VTR_default_PL_v4_0_0 = -DBL_MAX;
         const double parpe_jf_PL_v4_0_0 =   -DBL_MIN;
#endif
