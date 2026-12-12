/* Six prototypes here did not match the definitions in src/output/output.c.
   None of them has a C caller -- they are called from the eSS Fortran, which
   does not read this header -- so nothing ever forced the two to agree, and
   output.c did not include this header until phase 5. Which side was wrong
   has to be settled name by name, and the six split three and three.

   For printlocalsolverinsert_, printputmasterendlog_ and printrefset_ the
   DEFINITION was the truth and this header is what changed; the same held for
   cooperativegathertelement[int]_ (declared in method_module/
   parallel_functions.h) and for print_end_file_, where it was the CALL that
   was wrong.

   For the three adaptation printers below the FORTRAN CALL SITE was the truth
   and the definitions were short by five arguments. src/method_module_fortran/
   eSS/parallelscattersearchfunctions.f90 calls printadaptation_ with 10
   arguments (:399), printadaptationmaster_ with 14 (:2226) and
   printdesadaptationmaster_ with 12 (:2252); the definitions took 5, 9 and 7.
   The five extras are gsolver, size_dim_de, de_f, de_cr and mt_str -- three
   default INTEGER (int) and two REAL(KIND=SELECTED_REAL_KIND(P=15,R=307))
   (double). Benign on x86-64 SysV, where the surplus register arguments are
   simply never read, but the DE parameters never reached the log. The five
   parameters are restored on the definitions and here.

   Mind the order: printadaptation_ is called with gsolver, mt_str,
   size_dim_de, de_f, de_cr -- NOT the gsolver, size_dim_de, de_f, de_cr,
   mt_str of the two master printers. */
void printdesadaptationmaster_(void *, int *, int *, double *, int *, int *, double *, int *, int *, double *, double *, int *);   /* restored from the Fortran call site */
void printadaptationmaster_(void *, int *, int *, double *, int *, int *, int *, int *, double *, int *, int *, double *, double *, int *);   /* restored from the Fortran call site */
void printadaptation_(void *, double *, int *, int *, double *, int *, int *, int *, double *, double *);   /* restored from the Fortran call site */
int savehdf5solutions_(double *, int *, int *);
int savehdf5solutionspar_(double *, int *, int *, int *, const char *);
void initprintfile_(void *, double *, int *, int *, double *, long *, int *);
void printiterationcesslog_(void *,  double *, long *, double *, int *) ;
void printdescartsolution_(void *,  double *, int  *);
void printinititeration_(void *,  int *, double *);
void printlsinitlog_(void *, double * );
void printlocalsolverinsert_(void *, double *, double *, int *, int *, double *, double *);   /* arity/type corrected */
void printinitlocalsolverinsert_(void *, double *, double *, int * );
void printlsendlog_(void *, double *, double *, long *);
#ifdef MPI2
void printmasterocurrencesend_(void *, int *, int  *, int *, int *, int *, double * );
#endif
void printcomparenewsolutionmasterlog_(void *, double *, double *, double *, double *, double * );
void printputmasterlog_(void *, double *, double *, int * );
void printputcheckmasterlog_(void *, double *new_, double * );
void printreturnselectsolution_(void *,  double *, double *, double *, int * );
void printcheckvtr_(void *,  double *, long *,  double *, double * );
void printrecvmasterlog_(void *,  double *, double *, double *, int * ) ;
void printputmasterendlog_(void *, double *, double *, double *, int *);   /* arity/type corrected */
void printrefset_(void *, double *, int *, double *, int *, int *);   /* arity/type corrected */
void printrestart_(void *,  double * ) ;
void printrestartslave_(void *,  double * );
void printreplaceslavelog_(void *, double *, double *, int * );
void printreceivedslave_(void *, double *, double *) ;
void printdiscardreceivedslave_(void *, double *, double *, double * );
void printdiscardreceivedslave2_(void *, double *, double *, double * );
void printcomenewsolutionslavelog_(void *, double *new_, double *, double *, double * ) ;
void printfinalsendslavelog_(void *, double *new_, double * ) ;
void printiteration_(void *, int *, double *, long *, double *);
void printgant_(void *, double *, int *);
void printiterationcess_(void *, double *, long *, double *,
        int *, int *);
void printverboselocaloutput_(void *, int *, double *, double *,int *) ;
void printverboselocaloutput2_(void *, double *, int *);
void improvelocalsolver_(void *, double *, double * ) ;
void printshadenp0_(void *, int *);   /* HPCOPT_SHADE_NP0, experimental */
void print_verbose_local_success(experiment_total , int ) ;
void print_end_file_(experiment_total *, double *, double *, result_solver *) ;
void verboseiteration_(void *, int ,  double , double , double , long , int );
void verboseiterationfortran_(void *, int *, double *,  double *, double *, long *,
        int *, int *);
char * concat_char(int *, char *, char * );
void matlab_plot_file(experiment_total ,  char *,  char *, const char *, int , 
        const char *marca, int , int , int , int , int , int  );
void matlab_plot_file_gant(experiment_total ,  int , int , char* , int ) ;
int row_count(char* ) ;
double varianze(double *array, double , int ) ;
char select_color(int );
char select_marca(int ) ;
void plot_file(experiment_total , int , int , int );
void plot_file_cess(experiment_total , int , int , int );
void initoutputvars_(void *);
void updateresultsandprint_(void *, void *, double *, long *, double *, double * ) ;
void updateresultsandprintess_(void *, void *, double *, long *, double *, double *, double *, double *) ;
int updateresultsrandomsearch_(void *, void *, double *, double *, double * );
void init_message(int ,  experiment_total * , int) ;
void printresults_(void *, double *, long *, double *, double *, double *);
void printpercentage_(void *, double *, double *, double *);
void bechmark_message(experiment_total *, const char *);
/* The header printed before each run of a SWEEP. `family` is the label the
   benchmark family gave its suite_desc ("BBOB", "NIST", ...) and is printed
   verbatim; it used to be the literal "BBOB", which a NIST StRD sweep would
   have printed over its own 27 problems. NULL reads as "SUITE". */
void suite_run_header(const char *family, int fn, int run, int n_run,
                      double VTR, double max_eval, double maxtime);
void printtranslationmassage();
/* 1 when no evaluation of the run produced a usable cost, i.e. best_value
   is still the DBL_MAX init_result_data set. main_file.c exits 48 on it. */
int  run_found_no_evaluable_point(result_solver result);
/* Called from create_refset when the whole initial population failed:
   prints the banner and ends the job with exit code 48. Does not return. */
void noevaluablepointabort_(void *);
/* Clears the run-wide guard-skipped total. Called once per run from
   main_file.c, beside budget_global_reset. See output.c. */
void output_skipped_reset(void);
void printresults_end(experiment_total *, result_solver );
void printdescartsolution_(void *,  double *, int  *);
void plot(experiment_total *);
void graphs_message(experiment_total *);
void printsolution_(void *, double *, double *);
void printcombine_(void *, int *, double *) ;

