/* "input file" and not "XML input file".
 *
 * There are two input formats. A .json input reaches these very messages --
 * json_input.c has no field-mapping code of its own, it builds an XML document
 * in memory and hands it to the same loader -- so every refusal below was
 * telling a user who had written JSON to go and look at an XML file. The
 * numbers are untouched: ERROR[nn] is also the process exit code, and that is
 * what a pipeline reads.
 *
 * The eleven messages that said "in XML" for a value rather than for the file
 * (1-5, 9, 10, 12, 13, 36, 42) were the remainder, deferred once as a separate
 * edit; they now say "in the input file" like the rest. Nothing in the tree
 * matches on these strings -- the tests and the suite match on the ERROR[nn]
 * prefix and on the exit code, both untouched. */
#define error1 "\n*\tERROR[1]: Unknown option in the input file for selection algorithm."
#define error2 "\n*\tERROR[2]: Unknown option in the input file for replace algorithm."
#define error3 "\n*\tERROR[3]: Unknown option in the input file for mutation strategy."
#define error4 "\n*\tERROR[4]: Unknown option in the input file for parallel topology."
#define error5 "\n*\tERROR[5]: Unknown option in the input file for parallel parametters strategy."
#define error6 "\n*\tERROR[6]: Processor population matrix has an inadequate size. Remember: Proc matrix population = (NP / NPROC)."
#define error7 "\n*\tERROR[7]: The program is implemented with more than one processor, but the program is configured for sequential execution."
#define error8 "\n*\tERROR[8]: There was an error in the execution of the solver."
#define error9 "\n*\tERROR[9]: Unknown option in the input file for parallelization kind."
#define error10 "\n*\tERROR[10]: Unknown benchmark in the input file."
#define error11 "\n*\tERROR[11]: N2sol benchmark is specific for System Biology problems"
#define error12 "\n*\tERROR[12]: Unknown global solver in the input file"
#define error13 "\n*\tERROR[13]: Unknown local solver in the input file"
#define error14 "\n*\tERROR[14]: Incorrect ID in Systems Biology problem."
#define error15 "\n*\tERROR[15]: Incorrect ID in noiselessBBOB benchmark. Range of ID 1-24"
#define error16 "\n*\tERROR[16]: Incorrect ID in noiseBBOB benchmark. Range of ID 101-130"
#define error17 "\n*\tERROR[17]: typebench field must appear in input file"
#define error18 "\n*\tERROR[18]: id field must appear in input file"
#define error19 "\n*\tERROR[19]: evaluation field must appear in input file"
#define error20 "\n*\tERROR[20]: log_scale field must appear in input file"
#define error21 "\n*\tERROR[21]: output field must appear in input file"
#define error22 "\n*\tERROR[22]: verbose field must appear in input file"
#define error23 "\n*\tERROR[23]: local_search field must appear in input file"
#define error24 "\n*\tERROR[24]: ineq field must appear in input file"
#define error25 "\n*\tERROR[25]: int_var field must appear in input file"
#define error26 "\n*\tERROR[26]: bin_var field must appear in input file"
#define error27 "\n*\tERROR[27]: parallelization field must appear in input file"
#define error28 "\n*\tERROR[28]: run field must appear in input file"
#define error29 "\n*\tERROR[29]: method field must appear in input file"
#define error30 "\n*\tERROR[30]: VTR field must appear in input file"
#define error31 "\n*\tERROR[31]: Not run sequential eSS with MPI!"
#define error32 "\n*\tERROR[32]: Use MPI with this solver!"
#define error33 "\n*\tERROR[33]: Use -DOPENMP flag in the compilation!"
#define error34 "\n*\tERROR[34]: problem field must appear in input file"
#define error35 "\n*\tERROR[35]: dim field must appear in metadata problem in the input file"
#define error36 "\n*\tERROR[36]: upper bounds have to be defined in the input file"
#define error37 "\n*\tERROR[37]: number of bounds != dimension of the problem"
#define error38 "\n*\tERROR[38]: bounds are not defined"
#define error39 "\n*\tERROR[39]: saCeSS method needs more than 1 processor to work"
#define error40 "\n*\tERROR[40]: CeSS method needs more than 1 processor to work"
#define error41 "\n*\tERROR[41]: nl2sol local solver only can applied to problems created through AMIGO toolbox."
#define error42 "\n*\tERROR[42]: stopping_criteria field does not appears in the input file."
#define error43 "\n*\tERROR[43]: matlab problems are only compatible with GNU compilers."
#define error44 "\n*\tERROR[44]: a numeric field in the input is not a number."
#define error45 "\n*\tERROR[45]: a path given on the command line is too long."
/* NO LONGER RAISED (2026-10-23). typebench nist refused <log_scale> 1 at setup
   (benchmarks/nist/nist_bench.c, setup_nist_benchmark) from when the log scale
   translated the whole problem and so moved the certified point (3f73274) --
   the NIST boxes cross zero. Since 2026-10 the log scale only changes where new
   points are drawn, and the 2026-10-20 campaign runs
   NIST in both search spaces, so the setup accepts it. Kept defined so that
   the number 46 is not given to another error. */
#define error46 "\n*\tERROR[46]: typebench nist does not accept log_scale=1: the NIST boxes cross zero."
#define error47 "\n*\tERROR[47]: local solver fides.gn or fidesc.gn needs a problem class that exposes residuals (systemBiology_AMIGO, systemBiology_PETAB, pythonNLP, nist)."

/* Printed with fprintf(stderr), NEVER with perror: nothing here comes from a
   failed libc call, so the ": <strerror(errno)>" that perror appends is
   whatever the last unrelated call left in errno -- it read ": Cannot allocate
   memory" on a run that had allocated nothing. The reason the run found no
   evaluable point is printed from the counters next to this line
   (src/output/output.c, printresults_end and noevaluablepointabort_), which is
   where the numbers actually are. */
#define error48 "\n*\tERROR[48]: no evaluable point found."

/* 49 is not an ERROR[nn] string: it is the process exit code the eSS Fortran
   helpers in src/method_module_fortran/eSS/common_functions.f90 leave with when
   they are handed an array that is not ALLOCATED (HPCOPT_EXIT_UNALLOCATED_ARRAY
   there, one constant for the one failure class all twenty sites report). They
   used to CALL EXIT(status) with `status` never assigned, so the code was
   whatever the stack held -- 0 included, which made a hard abort look like a
   clean run to whatever queued it. Declared here so the next free code is
   visible next to the ones above. */

/* The NIST StRD family has exactly 27 problems and their ids are 1..27. The
   range is checked in manage_options (src/setup_benchmarks_HPC.c), where the
   other families check theirs, and again in setup_nist_benchmark -- the second
   check is the C seam's own, so a caller that reaches the setup by another
   route cannot size a buffer from a problem that does not exist. */
#define error50 "\n*\tERROR[50]: Incorrect ID in NIST StRD benchmark. Range of ID 1-27"

/* AN ALLOCATION THE NIST SETUP COULD NOT MAKE, which is a different thing from
   ERROR[50] and therefore has a different number. The three mallocs in
   setup_nist_benchmark (benchmarks/nist/nist_bench.c: the box, the table of
   start points, and the two start points themselves) used to exit 50 as well,
   so a run that died of a failed malloc reported "Incorrect ID ... Range of ID
   1-27" about an id that was perfectly correct, and the exit code said the same
   thing to whatever queued it. The condition a user can act on -- edit the id,
   or find out why this node has no memory -- is not the same condition, so it
   does not share the number. */
#define error51 "\n*\tERROR[51]: out of memory while setting up a NIST StRD problem."

/* A DIRECTORY THE RUN COULD NOT CREATE. The four mkdir() calls of the suite
   loop (src/main_file.c) threw their return value away, so a quota refusal --
   EDQUOT, which is exactly what task 6.3 met on this filesystem -- produced a
   run that walked all the way to exit code 0 with not one byte written
   anywhere. Nothing downstream can tell that apart from a sweep that simply
   found nothing, and a campaign of them reads as a campaign of empty results
   rather than as a full quota.
   AN EXISTING DIRECTORY IS NOT THIS ERROR: mkdir reports EEXIST for the p<N>
   directory of every repetition after the first, and that is the normal case.
   Printed with strerror(errno) beside it, because the one thing a user can act
   on here is WHICH refusal it was. */
#define error52 "\n*\tERROR[52]: could not create an output directory."

/* THE SAMPLING SPACE COULD NOT BE BUILT, or was missing, or built for another
   dimension, when a generator asked for it (src/method_module/sampling_space.c).
   Built by every family's setup (hpcopt_setup_sampling_space): it refuses a
   variable whose bound is not finite -- no point can be drawn in such a box, and
   the parser accepts an infinite side -- and the line after this one names it.
   Missing or of the wrong size is a defect of the library rather than of the
   input: going on would draw points from a box that does not belong to the
   problem. */
#define error61 "\n*\tERROR[61]: the sampling space of the problem cannot be built, or is missing or of the wrong size."

/* HPCOPT_CHECK_BOX=1 (a debug switch): a point outside the problem's box
   reached the objective or a local solver (src/method_module/
   evaluationinterface.c, hpcopt_check_box), or a generated point was mapped
   back outside it (src/method_module/sampling_space.c). The line after this
   one names the method, the call site and the variable. */
#define error60 "\n*\tERROR[60]: HPCOPT_CHECK_BOX: a point outside the problem box was generated, or reached the objective or a local solver."

/* <log_search> 1 ASKED FOR SOMETHING THE LOG VARIANT CANNOT RUN (internal note 2026-10-20-log-search-design), refused at
   setup by hpcopt_setup_sampling_space (src/method_module/sampling_space.c) before a
   single point is drawn; the line after it names the cause. 66: the method is not
   ScatterSearch or shade, <log_scale> is 0, or the problem has integer or binary
   variables. 67: a local solver the log variant does not run (the ones that
   evaluate through the map to natural x are listed in sampling_space.c,
   log_search_solvers, and named by the line after it). Since 2026-10-22 that
   list is every local solver the input accepts, so no input reaches 67: a name
   off the input's list is ERROR[13] first. It stays for a solver added to the
   input's list without a wrapper that applies E. */
#define error66 "\n*\tERROR[66]: <log_search> 1 cannot run this configuration."
#define error67 "\n*\tERROR[67]: <log_search> 1 cannot run this local solver."

/* HPCOPT_SHADE_NP0 (experimental; src/method_module/shade_np0.c): the initial
   population of the method shade, taken from the environment instead of the
   18*nvar rule, is not a decimal integer from 4 (SHADE_MIN_POPULATION, the size
   LPSR shrinks to) to 1000000000. Refused at setup, before any evaluation: a
   typo in a campaign script must not run the 18*nvar arm under another label.
   The line after this one quotes the value. */
#define error68 "\n*\tERROR[68]: HPCOPT_SHADE_NP0 is not a valid initial population for shade."
