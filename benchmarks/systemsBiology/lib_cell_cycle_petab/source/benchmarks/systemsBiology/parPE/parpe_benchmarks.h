#ifndef PARPE_BENCH

#define PARPE_BENCH

#include <float.h>

extern char *output_h5;
extern char *string_h5;
extern char* return_benchmark ;
extern int parpe_type ;
extern double parpe_VTR_default ;
extern double parpe_jf ;

#ifdef PEtab_PL_v3_0_0
//                 #include "PEtab_PL_v3_0_0_LS.h"
                 #include "PEtab_PL_v3_0_0_cost_function.h"
                 extern const char *string_h5_PL_v3_0_0;
                 extern const char* return_benchmark_PL_v3_0_0 ;
                 extern const int parpe_type_PL_v3_0_0 ;
                 extern const double parpe_VTR_default_PL_v3_0_0 ;
                 extern const double parpe_jf_PL_v3_0_0 ;
#endif

#ifdef PEtab_PL_v3_0_1
//                 #include "PEtab_PL_v3_0_1_LS.h"
                 #include "PEtab_PL_v3_0_1_cost_function.h"
                 extern const char *string_h5_PL_v3_0_1;
                 extern const char* return_benchmark_PL_v3_0_1 ;
                 extern const int parpe_type_PL_v3_0_1 ;
                 extern const double parpe_VTR_default_PL_v3_0_1 ;
                 extern const double parpe_jf_PL_v3_0_1 ;
#endif

#ifdef PEtab_PL_v3_1_0
//                 #include "PEtab_PL_v3_1_0_LS.h"
		 #include "PEtab_PL_v3_1_0_cost_function.h"
                 extern const char *string_h5_PL_v3_1_0;
                 extern const char* return_benchmark_PL_v3_1_0 ;
                 extern const int parpe_type_PL_v3_1_0 ;
                 extern const double parpe_VTR_default_PL_v3_1_0 ;
                 extern const double parpe_jf_PL_v3_1_0 ;
#endif

#ifdef PEtab_PL_v3_2_0
//                 #include "PEtab_PL_v3_2_0_LS.h"
                 #include "PEtab_PL_v3_2_0_cost_function.h"
                 extern const char *string_h5_PL_v3_2_0;
                 extern const char* return_benchmark_PL_v3_2_0 ;
                 extern const int parpe_type_PL_v3_2_0 ;
                 extern const double parpe_VTR_default_PL_v3_2_0 ;
                 extern const double parpe_jf_PL_v3_2_0 ;
#endif

#ifdef PEtab_PL_v4_0_0
//                 #include "PEtab_PL_v4_0_0_estimate_noise_LS.h"
                 #include "PEtab_PL_v4_0_0_estimate_noise_cost_function.h"
                 extern const char *string_h5_PL_v4_0_0;
                 extern const char* return_benchmark_PL_v4_0_0 ;
                 extern const int parpe_type_PL_v4_0_0 ;
                 extern const double parpe_VTR_default_PL_v4_0_0 ;
                 extern const double parpe_jf_PL_v4_0_0 ;
#endif


#endif
