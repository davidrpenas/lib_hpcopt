/**
 * @file input_module.c
 * @author David R. Penas
 * @brief File containing functions to parse the input XML, completing the main
 * struct of experiment_total data.
 */

#include <float.h>
#include <structure_paralleltestbed.h>
#include <stdio.h>
#include <errno.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <libxml/parser.h>
#include <libxml/tree.h>
/* The ERROR[nn] refusals below go out with fprintf(stderr), never with
   perror: none of them reports a failed libc call, so the ": <strerror(errno)>"
   perror appends is whatever an unrelated call left in errno -- it read
   ": Success" on every validator message. See the comment on error48 in
   def_errors.h. The numbers are untouched: ERROR[nn] is also the exit code. */
#include <def_errors.h>
#include <input_fields.h>
#include <ls_gn.h>
#include <hdf5.h>
#if  defined(OPENMP) 
    #include <omp.h>
#endif
#include <sys/stat.h> 
#include <math.h>

/* Every <point> is copied into a block of this size before its values are cut
   apart. The number lives here rather than at the malloc so that the copy and
   the allocation cannot drift apart -- which is exactly how the copy came to be
   unbounded. */
#define HPCOPT_POINT_TEXT_MAX 100000

/* NUMERIC FIELDS HAVE TO BE NUMBERS.
 *
 * atof/atoi return 0 for anything they cannot parse and give no way to tell
 * that apart from a genuine 0. So <maxtime>abc</maxtime>, a stray unit
 * (<maxtime>120s</maxtime>) or a decimal comma silently became 0 and the run
 * stopped on the first stopping-criteria check, looking like a converged run
 * that finished suspiciously fast. Same for <vtr> and <maxevaluation>.
 *
 * These parse with strtod/strtol and require the WHOLE field to be consumed,
 * surrounding whitespace aside -- <maxtime> 120 </maxtime> is how every input
 * in the tree writes it. On a bad value they name the field and the text and
 * exit with ERROR[44] instead of guessing. */
static void hpcopt_reject_field(const char *field, const char *text)
{
    printf("\n*\tERROR[44]: <%s> is not a number: \"%s\"\n",
           field != NULL ? field : "?", text != NULL ? text : "(null)");
    fprintf(stderr, "%s\n", error44);
    exit(44);
}

/* `allow_inf` because the two are not the same question. An infinite bound says
   something -- <cl> carries -inf in five of the templates, meaning that
   inequality has no lower bound -- while an infinite tolerance or target says
   nothing anyone can act on. A NaN is refused either way: every comparison
   against it is false, so whatever criterion it belongs to simply never fires
   and the run looks fine.

   The 'd' pass is for Fortran exponent notation. Sixteen input files write
   bounds as 5d0 or -2.048d0; strtod does not know that marker and atof did not
   either -- it stopped at the 'd' and returned the mantissa, which was correct
   only because every exponent in the tree happens to be zero. */
static double hpcopt_num_parse(const char *text, const char *field, int allow_inf)
{
    char buf[128];
    char *end = NULL;
    double v;
    size_t i, n;

    if (text == NULL) hpcopt_reject_field(field, text);
    n = strlen(text);
    if (n >= sizeof buf) hpcopt_reject_field(field, text);
    for (i = 0; i < n; i++)
        buf[i] = (text[i] == 'd') ? 'e' : ((text[i] == 'D') ? 'E' : text[i]);
    buf[n] = '\0';

    errno = 0;
    v = strtod(buf, &end);
    if (end == buf) hpcopt_reject_field(field, text);
    while (*end == ' ' || *end == '\t' || *end == '\n' || *end == '\r') end++;
    if (*end != '\0') hpcopt_reject_field(field, text);
    if (errno == ERANGE) hpcopt_reject_field(field, text);
    if (isnan(v)) hpcopt_reject_field(field, text);
    if (isinf(v) && !allow_inf) hpcopt_reject_field(field, text);
    return v;
}

static double hpcopt_num_field(const char *text, const char *field)
{
    return hpcopt_num_parse(text, field, 0);
}

/* lb, ub, cl, cu: an unbounded side is a legitimate thing to write. */
static double hpcopt_num_bound(const char *text, const char *field)
{
    return hpcopt_num_parse(text, field, 1);
}

static int hpcopt_int_field(const char *text, const char *field)
{
    char *end = NULL;
    long v;

    if (text == NULL) hpcopt_reject_field(field, text);
    errno = 0;
    v = strtol(text, &end, 10);
    if (end == text) hpcopt_reject_field(field, text);
    while (*end == ' ' || *end == '\t' || *end == '\n' || *end == '\r') end++;
    if (*end != '\0') hpcopt_reject_field(field, text);
    if (errno == ERANGE || v > 2147483647L || v < -2147483648L)
        hpcopt_reject_field(field, text);
    return (int) v;
}



/* UNKNOWN ELEMENTS WERE READ AND DROPPED WITHOUT A WORD.
 *
 * extract_element_uniq() asks for the elements it knows by name and never looks
 * at the rest, so every element the grammar does not have -- a typo, a field
 * that was renamed, a setting copied from another program -- simply was not
 * there as far as the parser was concerned. Nothing said so. The run then went
 * ahead with the default for a setting whose author believes they changed it,
 * which is the worst shape a configuration mistake can take: a complete,
 * plausible result for the wrong configuration.
 *
 * inputs/AMIGO/TEMPLATE_BBOB_noise.xml carried exactly that -- a <max_time>
 * under <parallelization> where the element the parser reads is
 * <migration_max_time> -- and the three B1 AMIGO templates carry a copy of
 * <ineq>/<neq>/<int_var>/<bin_var> inside <method>, where those four are read
 * from <problem> and nothing reads them.
 *
 * The list of what IS known is not written here: it is
 * include/input/input_fields.h, generated from tools/input_fields.py, the same
 * table inputs/json/schema.json comes from. Two lists would be two chances to
 * drift, and the whole point of this check is that it agrees with the schema
 * that documents it.
 *
 * A WARNING and not an error, deliberately, and on stderr so that the dump on
 * stdout stays a pure function of the input: the shipped inputs named above
 * would all stop loading otherwise, and this layer has no business refusing an
 * input over an element it can simply report.
 *
 * An unknown element is NOT recursed into. Its children belong to a block that
 * is not in the grammar either, so there is nothing to check them against and
 * one mistake would be reported as a dozen.
 */
static int g_warn_unknown = 1;

/* The JSON front end reports its own unknown KEYS -- with the key and the path
   spelled as the JSON writes them -- and then hands a generated XML document to
   load_configuration_from_doc, which would report the very same fields a second
   time in a spelling the author never wrote. It turns this walk off around that
   call. Declared in input_module.h. */
void input_set_unknown_warnings(int enabled)
{
    g_warn_unknown = (enabled != 0);
}

static void warn_unknown_elements(xmlNodePtr parent, const char *path, const char *label)
{
    xmlNodePtr n;
    char child[512];

    if (!g_warn_unknown || parent == NULL) return;

    for (n = parent->xmlChildrenNode; n != NULL; n = n->next) {
        const char *name;

        if (n->type != XML_ELEMENT_NODE) continue;   /* text, comments, PIs */
        name = (const char *) n->name;
        if (name == NULL) continue;

        if (!hpcopt_input_is_known(path, name)) {
            fprintf(stderr, "WARNING: unknown element <%s> in <%s> ignored\n",
                    name, label);
            continue;
        }
        if (path[0] == '\0') snprintf(child, sizeof child, "%s", name);
        else                 snprintf(child, sizeof child, "%s.%s", path, name);
        /* recursed into only when the child is itself a section of the grammar:
           a leaf (<lb>, the text of a <point>) has no elements to check */
        if (hpcopt_input_keys(child) != NULL)
            warn_unknown_elements(n, child, name);
    }
    fflush(stderr);
}


/* removeSpace strips blanks only; a comma-separated list may carry tabs or a
   line break around the names, which are not names either. */
static char *strip_blanks(char *str)
{
    char *p1 = str, *p2 = str;
    do {
        while (*p2 == ' ' || *p2 == '\t' || *p2 == '\n' || *p2 == '\r') p2++;
    } while ((*p1++ = *p2++));
    return str;
}

char* removeSpace(char *str) {
  char *p1 = str, *p2 = str;
  do 
    while (*p2 == ' ')
      p2++;
  while (*p1++ = *p2++);
  
  return str;
}

void removePoint(char *str) {
  char *p1 = str, *p2 = str;
  do 
    while (*p2 == '.')
      p2++;
  while (*p1++ = *p2++);
}


xmlNodePtr extract_init_node(xmlNodePtr cur, const char *name) {
    int exit;
    exit = 0;
    xmlNodePtr end_cur;
    
    end_cur = cur;
     while (end_cur != NULL && exit == 0)  {
        if (!xmlStrcmp(end_cur->name, (const xmlChar *) name )) {
            exit = 1;   
        } else {
            end_cur = end_cur->next;
        }
    }
    
    return end_cur;
} 


/* EVERY extract_element_uniq RESULT IS A FRESH ALLOCATION AND NOBODY FREED IT.
 *
 * There are ~147 calls per parse -- most fields are read twice, once to test
 * for NULL and once for the value -- and each returns its own malloc. Small
 * individually, but the whole set stayed alive for the life of the process, and
 * a BBOB campaign re-parses per function and per repetition.
 *
 * Rather than sprinkle free() over 147 call sites (and get one of them wrong),
 * the allocations are registered here and released in one go by
 * input_release_scratch(), which the caller invokes once the configuration has
 * been read. Nothing outside the parse keeps these pointers: the four sites
 * that hold one (the bounds and constraint strings) only strtok it into
 * numeric arrays and are done before the release. */
static char  **g_scratch     = NULL;
static size_t  g_scratch_n   = 0;
static size_t  g_scratch_cap = 0;

static void input_scratch_add(char *p)
{
    if (p == NULL) return;
    if (g_scratch_n == g_scratch_cap) {
        size_t cap = (g_scratch_cap == 0) ? 256 : g_scratch_cap * 2;
        char **tmp = (char **) realloc(g_scratch, cap * sizeof(char *));
        if (tmp == NULL) return;          /* out of memory: just do not track it */
        g_scratch = tmp;
        g_scratch_cap = cap;
    }
    g_scratch[g_scratch_n++] = p;
}

void input_release_scratch(void)
{
    size_t i;
    for (i = 0; i < g_scratch_n; ++i) free(g_scratch[i]);
    free(g_scratch);
    g_scratch = NULL;
    g_scratch_n = 0;
    g_scratch_cap = 0;
}

char*  extract_element_uniq(xmlDocPtr doc, xmlNodePtr cur, const char *name ) {
    xmlChar *key;
    xmlChar *output;
    
    
    cur = cur->xmlChildrenNode;

    output = NULL;
    while (cur != NULL) {
        if ((!xmlStrcmp(cur->name, (const xmlChar *)name)))  {
            key = xmlNodeListGetString(doc, cur->xmlChildrenNode, 1);
            /* An EMPTY element (<vtr></vtr>) makes xmlNodeListGetString return
             * NULL. xmlStrlen(NULL) is 0, but the memmove read from NULL and the
             * process died with SIGSEGV -- before validating anything at all, and
             * with RC=139, which in a pipeline says nothing about which field is
             * at fault. This applies to any field, and to the JSON path as well
             * ("maxtime": ""). An empty string is returned instead: the
             * validators further down already know how to complain about a value
             * that does not add up. */
            if (key == NULL) {
                output = (xmlChar *) malloc(sizeof (xmlChar));
                output[0] = '\0';
            } else {
                output = (xmlChar*) malloc(((xmlStrlen(key))+1) * sizeof (xmlChar));
                memmove(output,key,((xmlStrlen(key))+1)*sizeof(xmlChar));
                xmlFree(key);
            }
        }
        cur = cur->next;
    }
    input_scratch_add((char *) output);
    return (char *) output;
}


int  count_element_multi(xmlDocPtr doc, xmlNodePtr cur, const char *name) {
    xmlChar *key;
    xmlNodePtr cur_pre;
    cur_pre = cur->xmlChildrenNode;
    cur = cur->xmlChildrenNode;
    int hit;
 
    hit=0;
    while (cur_pre != NULL) {
        if ((!xmlStrcmp(cur_pre->name, (const xmlChar *)name)))  {
            key = xmlNodeListGetString(doc,cur_pre->xmlChildrenNode, 1);
            hit++;
        }
        cur_pre = cur_pre->next;
    } 
    
    return hit;
}

/* `cap` is the size of every vectorG[i], and it is a PARAMETER because the
   memmove below had no length of its own: it copied the whole element text into
   a 100000-byte block whatever the element held. A 120 kB <point> -- a
   generated input, a vector pasted twice -- therefore ran 20 kB past the end of
   a heap allocation, and what came out was "double free or corruption" or rc
   139, naming no field at all. The dimension check further down would have
   refused that point, but it runs after the copy. */
void  extract_element_multi(xmlDocPtr doc, xmlNodePtr cur, const char *name,  char **vectorG, size_t cap) {
    xmlChar *key, *fxxml;
    xmlChar *output;
    int counter;

    cur = cur->xmlChildrenNode;

    counter=0;
    while (cur != NULL) {
        if ((!xmlStrcmp(cur->name, (const xmlChar *)name)))  {
            key = xmlNodeListGetString(doc, cur->xmlChildrenNode, 1);
            /* An EMPTY element (<point></point>) makes xmlNodeListGetString
               return NULL. xmlStrlen(NULL) is 0, but the memmove still READS
               from NULL and the process died with SIGSEGV. Same defect that was
               fixed in extract_element_uniq; this is the multi variant, which
               is the route <point> takes. An empty string is stored instead and
               the dimension check downstream reports it properly. */
            if (key == NULL) {
                vectorG[counter][0] = '\0';
            } else {
                size_t len = (size_t) xmlStrlen(key);
                if (len + 1 > cap) {
                    printf("\n*\tERROR[37]: <%s> number %d is too long: %lu "
                           "characters, and the limit is %lu\n",
                           name, counter + 1, (unsigned long) len,
                           (unsigned long) (cap - 1));
                    xmlFree(key);
                    fprintf(stderr, "%s\n", error37);
                    exit(37);
                }
                memmove(vectorG[counter],key,(len+1)*sizeof(xmlChar));
                xmlFree(key);
            }
	    counter++;
        }

        cur = cur->next;
    }
}

void  extract_atribute_multi(xmlDocPtr doc, xmlNodePtr cur, const char *name, double *FX, const char *atrib) {
    xmlChar *key;
    xmlChar *output;
    int counter;

    cur = cur->xmlChildrenNode;

    counter=0;
    while (cur != NULL) {
        if ((!xmlStrcmp(cur->name, (const xmlChar *)name)))  {
        key = xmlGetProp(cur, atrib);
        if ( key != NULL ) {
            FX[counter]= hpcopt_num_field((char*) key, "point fx");
        } else  {
            FX[counter]= DBL_MAX;
	}

        xmlFree(key);
        counter++;
	}
        cur = cur->next;

    }
}





int extract_element_test(xmlDocPtr doc, xmlNodePtr *root, experiment_testbed *test) {
    xmlNodePtr cur, init_cur, stc_cur; 
    const char *name_exp;
    const char *name_exptype;
    const char *name_stc;    
    const char *name_bench_type;
    const char *name_bench_dim;
    const char *name_bench_min;
    const char *name_bench_max;
    const char *name_eval;
    const char *name_tol;
    const char *name_rep;
    const char *name_minDom, *name_maxDom;
    const char *name_scale_log;
    const char *name_log_search;
    char *vectorDim, *outputDim, *min, *max; 
    int *vectorsize;
    int i, size, hit;
    char const *noiseBBOB;
    char const *noiselessBBOB;
    char const *system;
    char const *name_output;    
    char const *name_verbose;
    char const *name_output_temp;
    char const *name_output_graph;  
    char const *name_init_point;
    char const *local_search;
    char const *local_gradient;
    char const * testname;
    char const * maxtimec;
    char const * LFSO;
    char const * idbench;
    char const * name_vtr;
    char const * name_n_run;
    char const * name_hdf5_output;
    char const * name_json_output;
    char const * name_logfile;
    char const * name_detail_output;
    char const * name_seed;

    testname = "test";
    noiseBBOB ="noiseBBOB";
    noiselessBBOB="noiselessBBOB";
    system="systemBiology";    
    LFSO = "LGSO";
    name_exp= "run";
    name_exptype= "exptype";
    name_stc= "stopping_criteria";
    name_bench_type= "typebench";    
    name_bench_dim= "dim";    
    name_bench_min= "min_bench";
    name_bench_max= "max_bench";
    name_eval= "maxevaluation";
    name_tol= "tolerance";
    name_rep= "repetitions";
    name_minDom = "minDomain";
    name_maxDom = "maxDomain";
    name_scale_log = "log_scale";
    name_log_search = "log_search";
    name_verbose =    "verbose";
    name_output = "output";
    name_output_temp = "output_temp";
    name_output_graph = "output_graph";
    name_init_point = "init_point";
    name_vtr = "vtr";
    name_n_run = "n_run";
    name_hdf5_output = "hdf5_output";
    name_json_output = "json_output";
    name_logfile = "logfile";
    name_detail_output = "detail_output";
    name_seed = "seed";
    local_search= "local_search";
    local_gradient= "gradient";
    maxtimec= "maxtime";
    idbench= "id";
    
    init_cur = (*root)->xmlChildrenNode;
    cur = extract_init_node(init_cur, name_exp);
    
    if (cur == NULL) {
        fprintf(stderr, "%s\n", error28);
        exit(28);
    }
    if (extract_element_uniq(doc,cur,name_bench_type) == NULL) {
        fprintf(stderr, "%s\n", error17);
        exit(17);
    }
    /* THIS ONE OUTLIVES THE PARSE, so it needs its own copy. removeSpace edits
       in place and returns the same pointer, so without the strdup this would
       hold a registry allocation that input_release_scratch() frees -- and the
       benchmark dispatch in setup_benchmarks_HPC.c would then strcmp freed
       memory and fall through to ERROR[10]. Measured exactly that before the
       strdup went in. Three fields are in this situation: bench.type,
       loptions->solver and loptions->finish. */
    test->bench.type = strdup(removeSpace(extract_element_uniq(doc,cur,name_bench_type)));
    
    if (extract_element_uniq(doc, cur, idbench) == NULL) {
        fprintf(stderr, "%s\n", error18);
        exit(18);
    }    
    /* labelled with the ELEMENT, not the struct member: an ERROR[44] used to say
       <current_bench>, a name that appears in no input */
    test->bench.current_bench = hpcopt_int_field(extract_element_uniq(doc, cur, idbench), "id");
    test->bench.use_amigo=0; 
    if (extract_element_uniq(doc, cur, name_scale_log) == NULL) {
        fprintf(stderr, "%s\n", error20);
        exit(20);
    }            
    test->_log = hpcopt_int_field(extract_element_uniq(doc, cur, name_scale_log), "log_scale");  

    /* <log_search> 1: ScatterSearch and shade search the sampling space itself
       (internal note 2026-10-20-log-search-design): a drawn point stays in its log
       coordinates and only the objective and the outputs see the natural one.
       Optional; absent is 0, the natural-coordinate search every run made before
       the field existed. 0 or 1 and nothing else, the <combination> precedent: a
       typo must not quietly mean "off". Which methods, local solvers and problems
       may use it is decided at setup (hpcopt_setup_sampling_space, ERROR[66] and
       ERROR[67]), not here, so that --dump-config prints what the input says. */
    if (extract_element_uniq(doc, cur, name_log_search) == NULL) {
        test->log_search = 0;
    } else {
        test->log_search = hpcopt_int_field(extract_element_uniq(doc, cur, name_log_search), "log_search");
        if (test->log_search != 0 && test->log_search != 1) {
            printf("\n*\tERROR[44]: <log_search> must be 0 or 1: %d\n", test->log_search);
            fprintf(stderr, "%s\n", error44);
            exit(44);
        }
    }
    
    /* THREE INDEPENDENT OUTPUT SWITCHES.
     *
     *   <detail_output>  the CSVs and logfiles as they have always been, left
     *                    on disk after the run.
     *   <hdf5_output>    one results.h5 gathering everything.
     *   <json_output>    one results.json gathering the same thing, in text.
     *
     * <output> is still accepted as the old name for <detail_output> so every
     * existing input keeps working; <detail_output> wins when both appear.
     *
     * test->output stays the INTERNAL switch for "write the CSVs", and it is on
     * whenever ANY of the three is on: both single-file formats build their csv
     * blocks by reading those files back during the run, so asking for either
     * one alone still needs them. With detail_output=0 they are deleted once
     * merged, which is what leaves a single self-contained file. */
    if (extract_element_uniq(doc, cur, name_detail_output) != NULL) {
        test->detail_output = hpcopt_int_field(extract_element_uniq(doc, cur, name_detail_output), "detail_output");
    } else if (extract_element_uniq(doc, cur, name_output) != NULL) {
        test->detail_output = hpcopt_int_field(extract_element_uniq(doc, cur, name_output), "output");
    } else {
        fprintf(stderr, "%s\n", error21);
        exit(21);
    }
    
    if (extract_element_uniq(doc, cur, name_verbose) == NULL) {
        fprintf(stderr, "%s\n", error22);
        exit(22);
    }      
    test->verbose = hpcopt_int_field(extract_element_uniq(doc, cur, name_verbose), "verbose"); 

    if (extract_element_uniq(doc, cur, name_hdf5_output) == NULL) test->hdf5_output = 0;
    else test->hdf5_output = hpcopt_int_field(extract_element_uniq(doc, cur, name_hdf5_output), "hdf5_output");

    if (extract_element_uniq(doc, cur, name_json_output) == NULL) test->json_output = 0;
    else test->json_output = hpcopt_int_field(extract_element_uniq(doc, cur, name_json_output), "json_output");

    /* <logfile> 0 drops the per-rank logfile_id<N> and nothing else: the merged
       results keep the curves, the best point and the CSVs. The logfile is the
       expensive output (a population dump per iteration, embedded in results.h5
       as /worker_N/log): 520 MB for a 3-hour 6-rank coshade run on AMIGO B4.
       Absent means 1, i.e. what the library has always done. */
    if (extract_element_uniq(doc, cur, name_logfile) == NULL) test->no_logfile = 0;
    else test->no_logfile = (hpcopt_int_field(extract_element_uniq(doc, cur, name_logfile), "logfile") == 0) ? 1 : 0;

    /* Optional. Without it the generators seed from the clock and the pid, as
       they always have, and the run cannot be repeated. A seed must be positive:
       0 is what "no seed given" is spelled as, so it cannot also be a seed. */
    if (extract_element_uniq(doc, cur, name_seed) == NULL) {
        test->seed_user = 0L;
    } else {
        test->seed_user = (long) hpcopt_int_field(extract_element_uniq(doc, cur, name_seed), "seed");
        if (test->seed_user < 0L) {
            printf("\n*\tERROR[44]: <seed> must be positive: %ld\n", test->seed_user);
            fprintf(stderr, "%s\n", error44);
            exit(44);
        }
    }

    test->output = (test->detail_output != 0 || test->hdf5_output != 0 ||
                    test->json_output != 0) ? 1 : 0;
    
    /* A <maxtime> WAS READ HERE, at run level, and thrown away. Nothing between
       this point and the read inside <stopping_criteria> forty lines down
       touches test->maxtime, and that one assigns in BOTH branches -- the value
       when the element is there, -1 when it is not -- so whatever this stored
       was overwritten every single time. Leaving it in said the element was
       accepted at two levels when only one of them has ever meant anything, and
       --dump-config could not show the difference because the dump only ever
       saw the second value. */
    if (extract_element_uniq(doc, cur, local_search) == NULL) {
        fprintf(stderr, "%s\n", error23);
        exit(23);
    }          
    test->local_search = hpcopt_int_field(extract_element_uniq(doc, cur, local_search), "local_search"); 
    
    stc_cur = cur->xmlChildrenNode;
    cur = extract_init_node(stc_cur, name_stc);
    if (cur == NULL) {
	fprintf(stderr, "%s\n", error42);
	exit(42);
    }

    if (extract_element_uniq(doc, cur, name_eval) == NULL) {
        fprintf(stderr, "%s\n", error19);
        exit(19);
    }
    test->max_eval = hpcopt_num_field(extract_element_uniq(doc,cur,name_eval), "maxevaluation");

    if (extract_element_uniq(doc,cur,maxtimec) == NULL) {
	test->maxtime=-1;
    } else    {
	test->maxtime = hpcopt_num_field(extract_element_uniq(doc,cur,maxtimec), "maxtime");
    } 

    if (extract_element_uniq(doc, cur, name_vtr) == NULL) {
        fprintf(stderr, "%s\n", error30);
        exit(30);
    }

    test->VTR = hpcopt_num_field(extract_element_uniq(doc,cur,name_vtr), "vtr");

    if (extract_element_uniq(doc, cur, name_n_run) == NULL) {
        test->n_run = 1;
    } else {
        test->n_run = hpcopt_int_field(extract_element_uniq(doc, cur, name_n_run), "n_run");
        if (test->n_run < 1) test->n_run = 1;
    }

    return 1;
}



int extract_element_method_ScatterSearch(xmlDocPtr doc, xmlNodePtr *root, experiment_method_ScatterSearch *method) {
    xmlNodePtr cur, init_cur,init_cur2, cur2; 

    const char *name_F;
    const char *name_CR;
    const char *name_Mt;

    const char *name_exp;
    const char *name_name;
    const char *int_var;
    const char *bin_var;
    const char *ineq;
    
    const char *user_optionsc;
    const char *weightc;
    const char *tolcc;
    const char *prob_boundc;
    const char *nstuck_solutionc;
    const char *strategyc;
    const char *inter_save;
    
    const char *global_optionsc;
    const char *dim_refc;
    const char *ndiversec;
    const char *initiatec;
    const char *combinationc;
    const char *regeneratec;
    const char *deletec;
    const char *intensc;
    const char *tolfc;
    const char *diverse_criteriac;
    const char *tolxc;
    const char *n_stuckc;

    const char * local_opstionsc;
    const char * tolc;
    const char * iterprintc;
    const char * n1c;
    const char * n2c;
    const char * balancec;
    const char * solverc;
    const char * finishc;
    const char * bestxc;
    const char * merit_filterc;
    const char * distance_filterc;
    const char * thfactorc;
    const char * maxdistfactorc;
    const char * wait_maxdist_limitc;
    const char * wait_th_limitc;
    const char * evalmaxc;
    const char * neq;

 
    evalmaxc = "evalmax";
    name_exp= "method";
    name_name = "name";
    
    user_optionsc = "user_options";
    weightc = "weight";
    tolcc = "tolc";
    prob_boundc = "prob_bound";
    nstuck_solutionc = "nstuck_solution";
    strategyc = "strategy";
    inter_save = "inter_save";
    
    global_optionsc="global_options";
    dim_refc="dim_ref";
    ndiversec="ndiverse"; 
    initiatec="initiate"; 
    combinationc="combination"; 
    regeneratec="regenerate"; 
    deletec="delete"; 
    intensc="intens"; 
    tolfc="tolf"; 
    diverse_criteriac="diverse_criteria"; 
    tolxc="tolx"; 
    n_stuckc="n_stuck"; 
    
    local_opstionsc = "local_options";
    tolc = "tol";
    iterprintc="iterprint";
    n1c="n1";
    n2c="n2";
    balancec="balance";
    finishc="finish";
    bestxc="bestx";
    merit_filterc="merit_filter";
    distance_filterc="distance_filter";
    thfactorc="thfactor";
    maxdistfactorc="maxdistfactor";
    wait_maxdist_limitc="wait_maxdist_limit";
    wait_th_limitc="wait_th_limit";
    solverc="solver";
    const char *local_solversc = "local_solvers";
    
    init_cur = (*root)->xmlChildrenNode;
    cur = extract_init_node(init_cur, name_exp);
    
    if (cur == NULL) {
        fprintf(stderr, "%s\n", error29);
        exit(29);
    }
      
    init_cur2 = cur->xmlChildrenNode;
    cur2 = extract_init_node(init_cur2, user_optionsc);
    if (cur2 != NULL ) {
        method->uoptions = (user_options *) malloc(sizeof(user_options));
        if ((extract_element_uniq(doc,cur2,weightc) != NULL ) &&
	   (strcmp(removeSpace(extract_element_uniq(doc,cur2,weightc)),"default")!=0))
	{                
                method->uoptions->weight = hpcopt_int_field(extract_element_uniq(doc,cur2,weightc), "weight");
        } 
        else  method->uoptions->weight = -1;

        if (( extract_element_uniq(doc,cur2,tolcc) != NULL ) &&
           (strcmp(removeSpace(extract_element_uniq(doc,cur2,tolcc)),"default")!=0))
        {
            method->uoptions->tolc = hpcopt_num_field(extract_element_uniq(doc,cur2,tolcc), "tolc");
        } else method->uoptions->tolc = -1.0;

        if (( extract_element_uniq(doc,cur2,prob_boundc) != NULL ) &&
           (strcmp(removeSpace(extract_element_uniq(doc,cur2,prob_boundc)),"default")!=0))
        {
            method->uoptions->prob_bound = hpcopt_num_field(extract_element_uniq(doc,cur2,prob_boundc), "prob_bound");
        } else  method->uoptions->prob_bound = -1.0;

        if ((  extract_element_uniq(doc,cur2,nstuck_solutionc) != NULL ) &&
	    (strcmp(removeSpace(extract_element_uniq(doc,cur2,nstuck_solutionc)),"default")!=0))
        {
            method->uoptions->nstuck_solution = hpcopt_int_field(extract_element_uniq(doc,cur2,nstuck_solutionc), "nstuck_solution");
        } else method->uoptions->nstuck_solution = -1;

        if (( extract_element_uniq(doc,cur2,strategyc) != NULL  ) &&
	    (strcmp(removeSpace(extract_element_uniq(doc,cur2,strategyc)),"default")!=0))
        {
            method->uoptions->strategy = hpcopt_int_field(extract_element_uniq(doc,cur2,strategyc), "strategy");
        } else method->uoptions->strategy = -1;

        if (( extract_element_uniq(doc,cur2,inter_save) != NULL  ) &&
            (strcmp(removeSpace(extract_element_uniq(doc,cur2,inter_save)),"default")!=0))
        {
            method->uoptions->inter_save = hpcopt_int_field(extract_element_uniq(doc,cur2,inter_save), "inter_save");
        } else method->uoptions->inter_save = -1;
    } else {
        method->uoptions = (user_options *) malloc(sizeof(user_options));
        method->uoptions->weight = -1;
        method->uoptions->tolc = -1.0;
        method->uoptions->prob_bound = -1.0;
        method->uoptions->nstuck_solution = -1;
        method->uoptions->strategy = -1;
        method->uoptions->inter_save = -1;        
    }
    
    cur2 = extract_init_node(init_cur2, global_optionsc);
    if (cur2 != NULL ) {
        method->goptions = (global_options *) malloc(sizeof(global_options));
        if ((extract_element_uniq(doc,cur2,dim_refc) != NULL ) &&
            (strcmp(removeSpace(extract_element_uniq(doc,cur2,dim_refc)),"default")!=0))
 	{
            method->goptions->dim_ref = hpcopt_int_field(extract_element_uniq(doc,cur2,dim_refc), "dim_ref");
        }  else method->goptions->dim_ref = -1;

        if ((extract_element_uniq(doc,cur2,ndiversec) != NULL ) &&
            (strcmp(removeSpace(extract_element_uniq(doc,cur2,ndiversec)),"default")!=0))
	{
            method->goptions->ndiverse = hpcopt_int_field(extract_element_uniq(doc,cur2,ndiversec), "ndiverse");
        } else method->goptions->ndiverse = -1;

        if (( extract_element_uniq(doc,cur2,initiatec) != NULL  ) &&
            (strcmp(removeSpace(extract_element_uniq(doc,cur2,initiatec)),"default")!=0))
	{
            method->goptions->initiate = hpcopt_int_field(extract_element_uniq(doc,cur2,initiatec), "initiate");
        }    else method->goptions->initiate = -1;

        if ( (extract_element_uniq(doc,cur2,combinationc) != NULL  ) &&
            (strcmp(removeSpace(extract_element_uniq(doc,cur2,combinationc)),"default")!=0))
	{
            method->goptions->combination = hpcopt_int_field(extract_element_uniq(doc,cur2,combinationc), "combination");
            /* There are two combination schemes and no third. Every kernel
               picks one with `.eq. 1` / `.eq. 2` and has NO else
               (scattersearchfunctions.f90:288, scattersearch.f90:213,
               cess.f90:270, essm.f90:244, acessdist.f90:250), and the merge
               that carries a user value into the defaults only tests `> 0`
               (same file, ~523). So <combination> 7 was carried all the way in,
               matched neither branch, and the run went on with the combination
               indices left as they were -- no message, and a different search
               from the one the input asked for. -1 is not checked here: that is
               the "the input did not say" sentinel of this struct, and it is
               set in the else branch below, not read from the input. */
            if (method->goptions->combination != 1 &&
                method->goptions->combination != 2) {
                printf("\n*\tERROR[44]: <combination> must be 1 or 2: %d\n",
                       method->goptions->combination);
                fprintf(stderr, "%s\n", error44);
                exit(44);
            }
        } else method->goptions->combination = -1;

        if ( ( extract_element_uniq(doc,cur2,regeneratec) != NULL ) &&  
            (strcmp(removeSpace(extract_element_uniq(doc,cur2,regeneratec)),"default")!=0))
	{
            method->goptions->regenerate = hpcopt_int_field(extract_element_uniq(doc,cur2,regeneratec), "regenerate");
        } else {
            /* THE ONE FIELD HERE WITH NO ELSE. Every sibling above and below
               assigns -1 when the element is absent or says "default";
               <regenerate> assigned nothing, so with the usual input -- which
               does not mention it -- the member kept whatever malloc had left
               in the block, and chargeglobaloptions_ handed that to Fortran.
               --dump-config is what made it visible.

               -1 and not 3: -1 is the "the input did not say" sentinel of this
               whole struct, and the value eSS itself presets
               opts1%globaloptions%regenerate to before chargeglobaloptions_
               overwrites it (scattersearchfunctions.f90:419). It is therefore
               the value that leaves the solver's own default,
               default1%globaloptions%regenerate = 3 (line 359 of the same
               file), standing -- which is what "absent" has to mean. Writing 3
               here would be this layer claiming a default that belongs to the
               solver. */
            method->goptions->regenerate = -1;
        }

        if (( extract_element_uniq(doc,cur2,deletec) != NULL  )  &&
            (strcmp(removeSpace(extract_element_uniq(doc,cur2,deletec)),"default")!=0))
	{
            /* strdup, LIKE ITS NEIGHBOURS loptions->solver AND loptions->finish.
               removeSpace edits in place and returns the same pointer, which is
               a registry allocation input_release_scratch() frees, so without
               the copy this member dangled the moment the parse was over: with
               <delete> never </delete> the field printed a different string on
               two runs of the SAME route -- the property block 1p exists to
               assert, failing in the parser and in both input formats equally.
               No shipped input writes <delete>, which is why nothing had hit
               it; validation/test_input_parity.py now writes one. */
            method->goptions->delete1 = strdup(removeSpace(extract_element_uniq(doc,cur2,deletec)));
        } else method->goptions->delete1 = "";

        if ( (extract_element_uniq(doc,cur2,intensc) != NULL ) &&
            (strcmp(removeSpace(extract_element_uniq(doc,cur2,intensc)),"default")!=0))
	{
            method->goptions->intens = hpcopt_int_field(extract_element_uniq(doc,cur2,intensc), "intens"); 
        } else method->goptions->intens = -1;

        if (( extract_element_uniq(doc,cur2,tolfc) != NULL ) &&
            (strcmp(removeSpace(extract_element_uniq(doc,cur2,tolfc)),"default")!=0))
	{
            method->goptions->tolf = hpcopt_num_field(extract_element_uniq(doc,cur2,tolfc), "tolf");
        } else  method->goptions->tolf  = -1.0;

        if (( extract_element_uniq(doc,cur2,diverse_criteriac) != NULL   ) &&
            (strcmp(removeSpace(extract_element_uniq(doc,cur2,diverse_criteriac)),"default")!=0))
	{
            method->goptions->diverse_criteria = hpcopt_int_field(extract_element_uniq(doc,cur2,diverse_criteriac), "diverse_criteria");
        } else method->goptions->diverse_criteria = -1;

        if (( extract_element_uniq(doc,cur2,tolxc) != NULL  ) &&
            (strcmp(removeSpace(extract_element_uniq(doc,cur2,tolxc)),"default")!=0))
	{
            method->goptions->tolx = hpcopt_num_field(extract_element_uniq(doc,cur2,tolxc), "tolx");
        } else method->goptions->tolx = -1.0;

        if (( extract_element_uniq(doc,cur2,n_stuckc) != NULL ) &&
            (strcmp(removeSpace(extract_element_uniq(doc,cur2,n_stuckc)),"default")!=0))
	{
            method->goptions->n_stuck = hpcopt_int_field(extract_element_uniq(doc,cur2,n_stuckc), "n_stuck");
        } else method->goptions->n_stuck = -1;

    } else {
        method->goptions = (global_options *) malloc(sizeof(global_options));
        method->goptions->dim_ref = -1;
        method->goptions->ndiverse = -1;
        method->goptions->initiate = -1;
        method->goptions->combination = -1;
        /* The same hole, in the branch where there is no <global_options> block
           at all: every other member of this struct was given its sentinel here
           and <regenerate> was skipped, so the field was uninitialised on this
           path too. */
        method->goptions->regenerate = -1;
        method->goptions->delete1 = "";
        method->goptions->intens = -1;
        method->goptions->tolf  = -1.0;
        method->goptions->diverse_criteria = -1;
        method->goptions->tolx = -1.0;
        method->goptions->n_stuck = -1;        
    }

    cur2 = extract_init_node(init_cur2, local_opstionsc);

    if (cur2 != NULL ) {
        method->loptions = (local_options *) malloc(sizeof(local_options));
        if ((  extract_element_uniq(doc,cur2,tolc) != NULL ) &&
            (strcmp(removeSpace(extract_element_uniq(doc,cur2,tolc)),"default")!=0))
        {
            method->loptions->tol = hpcopt_int_field(extract_element_uniq(doc,cur2,tolc), "tol"); 
        } else method->loptions->tol = -1;

        if (( extract_element_uniq(doc,cur2,iterprintc) != NULL ) &&
            (strcmp(removeSpace(extract_element_uniq(doc,cur2,iterprintc)),"default")!=0)){
            method->loptions->iterprint = hpcopt_int_field(extract_element_uniq(doc,cur2,iterprintc), "iterprint"); 
        } else method->loptions->iterprint = -1;

        if ((  extract_element_uniq(doc,cur2,n1c) != NULL )  &&
            (strcmp(removeSpace(extract_element_uniq(doc,cur2,n1c)),"default")!=0)){
            method->loptions->n1 = hpcopt_int_field(extract_element_uniq(doc,cur2,n1c), "n1"); 
        } else method->loptions->n1 = -1;

        if ((  extract_element_uniq(doc,cur2,n2c) != NULL )  &&
            (strcmp(removeSpace(extract_element_uniq(doc,cur2,n2c)),"default")!=0)){
                method->loptions->n2 = hpcopt_int_field(extract_element_uniq(doc,cur2,n2c), "n2"); 
        } else  method->loptions->n2 = -1;

        if (( extract_element_uniq(doc,cur2,balancec) != NULL ) &&
            (strcmp(removeSpace(extract_element_uniq(doc,cur2,balancec)),"default")!=0)){
            method->loptions->balance = hpcopt_num_field(extract_element_uniq(doc,cur2,balancec), "balance");
        } else method->loptions->balance = -1;

        if ((  extract_element_uniq(doc,cur2,evalmaxc) != NULL )  &&
            (strcmp(removeSpace(extract_element_uniq(doc,cur2,evalmaxc)),"default")!=0)){
                method->loptions->evalmax = hpcopt_int_field(extract_element_uniq(doc,cur2,evalmaxc), "evalmax"); 
        } else  method->loptions->evalmax = 5000;
        
		if ( extract_element_uniq(doc,cur2,solverc) != NULL ) {
			method->loptions->solver = strdup(removeSpace(extract_element_uniq(doc,cur2,solverc)));
			/* THE LIST LIVES IN ONE PLACE NOW. It used to be thirteen
			 * strcmp calls here and the same thirteen names again in
			 * tools/input_fields.py, which is two lists to keep in step and
			 * only one of them compiled by anything. hpcopt_local_solvers is
			 * the generated one, so the parser and inputs/json/schema.json
			 * cannot disagree about what a local solver is.
			 *
			 * ipopt IS STILL LEFT OUT, in the table, for the reason it was
			 * left out here: its dispatch branch (localsolver.f90:242-246) is
			 * commented out, so accepting it turned it into a SILENT no-op --
			 * measured: 759 local searches in 300 s, 0 improvements and RC=0,
			 * without a single warning. The empty string IS in the list: that
			 * is what an absent <solver> is set to, and an input may write it.
			 */
			if (!hpcopt_input_in_list(hpcopt_local_solvers, method->loptions->solver))
			{
				printf("\n*\tERROR[13]: <solver> is not a local solver: \"%s\"\n",
				       method->loptions->solver);
				fprintf(stderr, "%s\n", error13);
				exit(13);
			}
		} else  method->loptions->solver = "";

        /* <local_solvers>: the two arms of a roulette (shade, coshade), which
         * used to be written in the Fortran (dhc / nl2sol.dn2gb). Exactly two
         * names, each from the <solver> list, and not together with a
         * non-empty <solver>: one field says what the local search is. Stored
         * canonical, "a,b" with no blanks, so the Fortran splits on the comma.
         * There is no default on purpose: a roulette without the field is an
         * error in the kernel that needs it, never a pair chosen by the code. */
        if ( extract_element_uniq(doc,cur2,local_solversc) != NULL ) {
            char *raw = strdup((const char *) extract_element_uniq(doc,cur2,local_solversc));
            char *canon = calloc(strlen(raw) + 2, 1);
            char *tok, *save = NULL;
            int n = 0;
            for (tok = strtok_r(raw, ",", &save); tok != NULL; tok = strtok_r(NULL, ",", &save)) {
                char *name = strip_blanks(tok);
                if (name[0] == '\0' || !hpcopt_input_in_list(hpcopt_local_solvers, name)) {
                    printf("\n*\tERROR[13]: <local_solvers> names a solver that is not in the list: \"%s\"\n", name);
                    fprintf(stderr, "%s\n", error13);
                    exit(13);
                }
                if (n > 0) strcat(canon, ",");
                strcat(canon, name);
                n++;
            }
            if (n != 2) {
                printf("\n*\tERROR[13]: <local_solvers> must name exactly two solvers, comma-separated,"
                       " it names %d: \"%s\"\n", n, canon);
                fprintf(stderr, "%s\n", error13);
                exit(13);
            }
            if (method->loptions->solver[0] != '\0') {
                printf("\n*\tERROR[13]: <local_solvers> and a non-empty <solver> together: choose one"
                       " (a fixed solver, or the pair for the roulette)\n");
                fprintf(stderr, "%s\n", error13);
                exit(13);
            }
            free(raw);
            method->loptions->local_solvers = canon;
        } else method->loptions->local_solvers = "";
        
        if (( extract_element_uniq(doc,cur2,finishc) != NULL ) &&
            (strcmp(removeSpace(extract_element_uniq(doc,cur2,finishc)),"default")!=0)){
            method->loptions->finish = strdup(removeSpace(extract_element_uniq(doc,cur2,finishc)));
            /* <finish> WAS READ AND NEVER CHECKED, while <solver> ten lines up
               was checked against the whitelist. The two slots are the same
               thing to the program that uses them: localsolver.f90 dispatches
               both through one table -- which is why the fides.gn and the misqp
               checks further down already test both -- so a typo in <finish>
               matched no branch there and the final refinement simply did not
               happen. No message, and a run that reports a solution eSS never
               polished. Every shipped input writes <finish> inside an XML
               comment, which is why nothing had hit it.

               Same list and same exit code as <solver>: one whitelist for one
               concept. "default" is taken by the test above, as it is for every
               other field of this block -- unlike <solver>, which has no
               "default" spelling at all. */
            if (!hpcopt_input_in_list(hpcopt_local_solvers, method->loptions->finish)) {
                printf("\n*\tERROR[13]: <finish> is not a local solver: \"%s\"\n",
                       method->loptions->finish);
                fprintf(stderr, "%s\n", error13);
                exit(13);
            }
        } else  method->loptions->finish = NULL;

        if (( extract_element_uniq(doc,cur2,bestxc) != NULL )  &&
            (strcmp(removeSpace(extract_element_uniq(doc,cur2,bestxc)),"default")!=0)){
            method->loptions->bestx = hpcopt_int_field(extract_element_uniq(doc,cur2,bestxc), "bestx"); 
        } else method->loptions->bestx = -1;

        if ((  extract_element_uniq(doc,cur2,merit_filterc) != NULL  ) &&
            (strcmp(removeSpace(extract_element_uniq(doc,cur2,merit_filterc)),"default")!=0)){
            method->loptions->merit_filter = hpcopt_int_field(extract_element_uniq(doc,cur2,merit_filterc), "merit_filter"); 
        } else method->loptions->merit_filter = -1;

        if (( extract_element_uniq(doc,cur2,distance_filterc) != NULL  ) &&
            (strcmp(removeSpace(extract_element_uniq(doc,cur2,distance_filterc)),"default")!=0)){
            method->loptions->distance_filter = hpcopt_int_field(extract_element_uniq(doc,cur2,distance_filterc), "distance_filter"); 
        } else method->loptions->distance_filter = -1;

        if ((   extract_element_uniq(doc,cur2,thfactorc) != NULL  ) &&
            (strcmp(removeSpace(extract_element_uniq(doc,cur2,thfactorc)),"default")!=0)){
            method->loptions->thfactor = hpcopt_num_field(extract_element_uniq(doc,cur2,thfactorc), "thfactor");
        } else method->loptions->thfactor = -1.0;

        if ((  extract_element_uniq(doc,cur2,maxdistfactorc) != NULL ) &&
            (strcmp(removeSpace(extract_element_uniq(doc,cur2, maxdistfactorc)),"default")!=0)){
            method->loptions->maxdistfactor = hpcopt_num_field(extract_element_uniq(doc,cur2,maxdistfactorc), "maxdistfactor");
        } else method->loptions->maxdistfactor = -1.0;

        if (( extract_element_uniq(doc,cur2,wait_maxdist_limitc) != NULL  ) &&
            (strcmp(removeSpace(extract_element_uniq(doc,cur2,wait_maxdist_limitc)),"default")!=0)){
            method->loptions->wait_maxdist_limit = hpcopt_int_field(extract_element_uniq(doc,cur2,wait_maxdist_limitc), "wait_maxdist_limit"); 
        } else method->loptions->wait_maxdist_limit = -1;

        if (( extract_element_uniq(doc,cur2,wait_th_limitc) != NULL  ) && 
            (strcmp(removeSpace(extract_element_uniq(doc,cur2,wait_th_limitc)),"default")!=0)){
            method->loptions->wait_th_limit = hpcopt_int_field(extract_element_uniq(doc,cur2,wait_th_limitc), "wait_th_limit"); 
        } else method->loptions->wait_th_limit = -1;

    } else {
        method->loptions = (local_options *) malloc(sizeof(local_options));
        method->loptions->finish = NULL;
        /* -2, and this is the ONLY place that writes it. This is the branch
           where the XML has no <local_options> block at all, and n1 is what
           chargelocaloptions (structure_paralleltestbed.c) reads to decide
           exactly that: no block, no local search, localoptions%empty = 1.
           It cannot be -1, because -1 is what <n1> default parses to fifty
           lines above and that value has to REACH Fortran, where
           initlocaloptions resolves it to 1 like every other "default" this
           parser maps to -1. One field cannot mean both "the user asked for
           the default cadence" and "there is nothing here to configure":
           conflating them switched the local search off entirely for an input
           that said <n1> default. */
        method->loptions->n1 = -2;
        method->loptions->n2 = -1;
        method->loptions->tol = -1;
        method->loptions->iterprint = -1;
        method->loptions->balance = -1;
        method->loptions->evalmax = 5000;
        method->loptions->solver = "";
        method->loptions->local_solvers = "";
        method->loptions->bestx = -1;
        method->loptions->merit_filter = -1;
        method->loptions->distance_filter = -1;
        method->loptions->tol = -1;
        method->loptions->thfactor = -1.0;
        method->loptions->maxdistfactor = -1.0;
        method->loptions->wait_maxdist_limit = -1;
        method->loptions->wait_th_limit = -1;
    }

    return 1;
}

int extract_element_parallelization(xmlDocPtr doc, xmlNodePtr *root, parallelization_strategy *parallel) {
    xmlNodePtr cur, init_cur; 
        
    const char *name_exp;    
    const char *name_evals_threshold;
    const char *name_mult_num_sendSol;
    const char *name_minimum_num_sendSol;
    const char *name_max_time_ite;
    const char *name_reception_threshold;
    name_exp= "parallelization";    
    name_evals_threshold= "evals_threshold";
    name_mult_num_sendSol= "mult_num_sendSol";
    name_minimum_num_sendSol= "minimum_num_sendSol";
    name_max_time_ite = "migration_max_time";
    name_reception_threshold= "reception_threshold";
    
    init_cur = (*root)->xmlChildrenNode;
    cur = extract_init_node(init_cur, name_exp);
        
    
    /* The eight fields below are read elsewhere (migration_size and
     * migration_freq_ite in parallel_functions.c and
     * parallel_functions_cooperative_eSS.c; commu, islandstrategy, topology,
     * SelectionPolicy and ReplacePolicy in structure_paralleltestbed.c and
     * common_solver_operations.c) but nothing ever writes them: the struct comes
     * straight from malloc, so their values were whatever the heap held. That is
     * zero on a fresh heap, which is why the cooperative methods appear to work,
     * but it is luck and not a contract. Start them from a known state so the
     * behaviour is the same on every allocator, and so a pointer that does reach
     * a strcmp faults at NULL instead of at a different address each run. */
    parallel->migration_size = 0;
    parallel->migration_freq_ite = 0;
    parallel->max_time = 0.0;
    parallel->commu = NULL;
    parallel->islandstrategy = NULL;
    parallel->topology = NULL;
    parallel->SelectionPolicy = NULL;
    parallel->ReplacePolicy = NULL;

    /* NULL-guarded so a missing <parallelization> field uses a default instead of crashing */
    { char *v;
      v = extract_element_uniq(doc,cur,name_reception_threshold);  parallel->reception_threshold  = v ? hpcopt_int_field(v, "reception_threshold") : 1;
      v = extract_element_uniq(doc,cur,name_evals_threshold);      parallel->evals_threshold      = v ? hpcopt_int_field(v, "evals_threshold") : 1000;
      v = extract_element_uniq(doc,cur,name_mult_num_sendSol);     parallel->mult_num_sendSol     = v ? hpcopt_int_field(v, "mult_num_sendSol") : 10;
      v = extract_element_uniq(doc,cur,name_minimum_num_sendSol);  parallel->minimum_num_sendSol  = v ? hpcopt_int_field(v, "minimum_num_sendSol") : 20;
      /* labelled <migration_max_time>, the element, and not max_time_ite, the
         struct member an ERROR[44] used to name */
      v = extract_element_uniq(doc,cur,name_max_time_ite);         parallel->max_time_ite         = v ? hpcopt_num_field(v, "migration_max_time") : 10.0;
    }
     
    return 1;
}


int extract_element_problem(xmlDocPtr doc, xmlNodePtr *root, experiment_total *exptotal,experiment_testbed *test ) {
    xmlNodePtr cur, init_cur, children_problem, children_points, curchildren;
    const char *name_exp,*atrib;
    const char *name_vtr;
    const char *name_dim, *int_var, *bin_var, *ineq, *neq;
    const char *name_sol, *name_bounds, *name_ub, *name_lb, *name_r;
    char *pt;
    int counter;
    char *max_dom, *min_dom;
    char **vector_char;
    int i;    
    const char *cl_s, *cu_s;
    char *max_const,*min_const;
    int SIZE_STRING;
    SIZE_STRING=1000000;
    cl_s="cl";
    cu_s="cu";
    name_dim="dim";
    name_exp= "problem";
    name_bounds= "bounds";
    name_sol="point";
    name_ub="ub";
    name_lb="lb";
    name_vtr="vtr";
    atrib="fx";
    int_var = "int_var";
    bin_var = "bin_var";
    ineq = "ineq";
    neq  = "neq";

    init_cur = (*root)->xmlChildrenNode;
    cur = extract_init_node(init_cur, name_exp);
    
    if (cur == NULL) {
        fprintf(stderr, "%s\n", error34);
        exit(34);
    }

    if (extract_element_uniq(doc,cur,int_var) == NULL) {
        fprintf(stderr, "%s\n", error25);
        exit(25);
    }
    test->int_var = hpcopt_int_field(extract_element_uniq(doc,cur,int_var), "int_var");

    if (extract_element_uniq(doc,cur,bin_var) == NULL) {
        fprintf(stderr, "%s\n", error26);
        exit(26);
    }
    test->bin_var = hpcopt_int_field(extract_element_uniq(doc,cur,bin_var), "bin_var");

    if (extract_element_uniq(doc,cur,ineq) == NULL) {
        fprintf(stderr, "%s\n", error24);
        exit(24);
    }
    test->ineq = hpcopt_int_field(extract_element_uniq(doc,cur,ineq), "ineq");

    if (extract_element_uniq(doc,cur,neq) == NULL) {
        fprintf(stderr, "%s\n", error24);
        exit(24);
    }
    test->neq = hpcopt_int_field(extract_element_uniq(doc,cur,neq), "neq");


        
//    if (extract_element_uniq(doc, cur, name_vtr) == NULL) {
//        fprintf(stderr, "%s\n", error30);
//       exit(30);
//    }
   
//    test->VTR = hpcopt_num_field(extract_element_uniq(doc,cur,name_vtr), "VTR");
	
    if (extract_element_uniq(doc, cur, name_dim) == NULL) {
        fprintf(stderr, "%s\n", error35);
        exit(35);
    }          
    test->bench.dim = hpcopt_int_field(extract_element_uniq(doc, cur, name_dim), "dim"); 
    if (extract_element_uniq(doc, cur, name_ub) == NULL) {
        fprintf(stderr, "%s\n", error36);
        exit(36);
    }

//MAX DOMAIN
    /* the malloc(SIZE_STRING) that used to be here was a dead store:
       extract_element_uniq returns its own allocation and overwrote it on the
       very next line. SIZE_STRING is 1000000, and the same pattern appeared at
       four bounds/constraint sites -- 4 MB leaked on every parse. */
    max_dom = extract_element_uniq(doc, cur, name_ub);
    if (max_dom == NULL) {
        fprintf(stderr, "%s\n", error38);
        exit(38);
    }
    test->bench.max_dom = (double *) malloc(test->bench.dim* sizeof (double) );
    counter=0;
    pt = strtok (max_dom,",");
    while (pt != NULL) {
        /* THE CHECK BELOW COMES TOO LATE. The loop wrote test->bench.max_dom[counter] for
           every comma-separated value in the input, and only afterwards
           compared counter against the allocated size -- so an input declaring
           more values than the dimension overflowed the heap before the error
           could be reported. The write is bounded here; counter keeps counting
           so the check still sees the real number. */
        if (counter < test->bench.dim) test->bench.max_dom[counter] = hpcopt_num_bound(pt, "ub");
        pt = strtok (NULL, ",");
	counter++;
    }    		
    if (counter != test->bench.dim){
        fprintf(stderr, "%s\n", error37);
        exit(37);
    }
    /* freed by input_release_scratch() */

// MIN DOMAIN
    min_dom = extract_element_uniq(doc, cur, name_lb);
    if (min_dom == NULL) {
        fprintf(stderr, "%s\n", error38);
        exit(38);	
    }
    test->bench.min_dom = (double *) malloc(test->bench.dim* sizeof (double) );
    counter=0;
    pt = strtok (min_dom,",");
    while (pt != NULL) {
        /* THE CHECK BELOW COMES TOO LATE. The loop wrote test->bench.min_dom[counter] for
           every comma-separated value in the input, and only afterwards
           compared counter against the allocated size -- so an input declaring
           more values than the dimension overflowed the heap before the error
           could be reported. The write is bounded here; counter keeps counting
           so the check still sees the real number. */
        if (counter < test->bench.dim) test->bench.min_dom[counter] = hpcopt_num_bound(pt, "lb");
        pt = strtok (NULL, ",");
        counter++;
    }
    if (counter != test->bench.dim){
        fprintf(stderr, "%s\n", error37);
        exit(37);
    }
    /* freed by input_release_scratch() */
// CONSTRAINTS MIN
    if (extract_element_uniq(doc, cur, cl_s) != NULL){
    min_const = extract_element_uniq(doc, cur, cl_s);
    if (min_const == NULL) {
        fprintf(stderr, "%s\n", error38);
        exit(38);
    }
    test->bench.CL = (double *) malloc((*exptotal).test.ineq * sizeof (double) );
    counter=0;
    pt = strtok (min_const,",");
    while (pt != NULL) {
        /* THE CHECK BELOW COMES TOO LATE. The loop wrote test->bench.CL[counter] for
           every comma-separated value in the input, and only afterwards
           compared counter against the allocated size -- so an input declaring
           more values than the dimension overflowed the heap before the error
           could be reported. The write is bounded here; counter keeps counting
           so the check still sees the real number. */
        if (counter < (*exptotal).test.ineq) test->bench.CL[counter] = hpcopt_num_bound(pt, "cl");
        pt = strtok (NULL, ",");
        counter++;
    }
    if (counter != (*exptotal).test.ineq){
        fprintf(stderr, "%s\n", error37);
        exit(37);
    }
    /* freed by input_release_scratch() */
    }
// CONSTRAINTS MAX
    if (extract_element_uniq(doc, cur, cu_s) != NULL){
    max_const = extract_element_uniq(doc, cur, cu_s);
    if (max_const == NULL) {
        fprintf(stderr, "%s\n", error38);
        exit(38);
    }
    test->bench.CU = (double *) malloc((*exptotal).test.ineq * sizeof (double) );
    counter=0;
    pt = strtok (max_const,",");
    while (pt != NULL) {
        /* THE CHECK BELOW COMES TOO LATE. The loop wrote test->bench.CU[counter] for
           every comma-separated value in the input, and only afterwards
           compared counter against the allocated size -- so an input declaring
           more values than the dimension overflowed the heap before the error
           could be reported. The write is bounded here; counter keeps counting
           so the check still sees the real number. */
        if (counter < (*exptotal).test.ineq) test->bench.CU[counter] = hpcopt_num_bound(pt, "cu");
        pt = strtok (NULL, ",");
        counter++;
    }
    if (counter != (*exptotal).test.ineq){
        fprintf(stderr, "%s\n", error37);
        exit(37);
    }
    /* freed by input_release_scratch() */
    }

    /* Declaring inequalities without their bounds used to parse. CL and CU were
       then never allocated, chargeboundsnconst_ skipped the copy because it
       tests for NULL, and the Fortran arrays went into every penalty
       calculation holding whatever the heap had left there. */
    if ((*exptotal).test.ineq > 0 &&
        (extract_element_uniq(doc, cur, cl_s) == NULL ||
         extract_element_uniq(doc, cur, cu_s) == NULL)) {
        printf("\n*\tERROR[38]: <cl> and <cu> are required when <ineq> is %d\n",
               (*exptotal).test.ineq);
        fprintf(stderr, "%s\n", error38);
        exit(38);
    }

// INIT POINT
    if (extract_element_uniq(doc, cur, name_sol) != NULL){
	test->bench.number_init_sol = count_element_multi(doc, cur, name_sol);
	
        test->bench.X0 = (double **) malloc( test->bench.number_init_sol * sizeof(double *) );
        test->bench.F0 = (double *) malloc( test->bench.number_init_sol * sizeof(double));	
        
        vector_char = (char **) malloc(test->bench.number_init_sol* sizeof(char *) );
	for (i=0;i<test->bench.number_init_sol;i++) {
	     vector_char[i] = (char *) malloc(HPCOPT_POINT_TEXT_MAX* sizeof(char));
	     test->bench.X0[i] = (double *) malloc(test->bench.dim*sizeof(double));
	}
	extract_element_multi(doc,cur,name_sol,vector_char,HPCOPT_POINT_TEXT_MAX);
        for (i=0;i<test->bench.number_init_sol;i++) {
    		counter=0;
    		pt = strtok (vector_char[i],",");
    		while (pt != NULL) {
       	     		/* X0[i] holds dim doubles, and unlike the bounds above this
       	     		   loop had NO check at all, before or after: a <point> with
       	     		   more values than the dimension overflowed the heap and
       	     		   nothing was ever reported. */
       	     		if (counter < test->bench.dim)
       	     		        test->bench.X0[i][counter] = hpcopt_num_field(pt, "point");
	        	pt = strtok (NULL, ",");
	        	counter++;
	    	}
	    	if (counter != test->bench.dim) {
	    	        printf("\n*\tERROR[37]: <point> number %d has %d values "
	    	               "and the problem dimension is %d.\n",
	    	               i + 1, counter, test->bench.dim);
	    	        fprintf(stderr, "%s\n", error37);
	    	        exit(37);
	    	}
	}

        extract_atribute_multi(doc,cur,name_sol,test->bench.F0,atrib);

    } else  {
	test->bench.number_init_sol=0;
    }
  
    for (i=0;i<test->bench.number_init_sol;i++) {
	free(vector_char[i]);
    }
   // free(vector_char);
 
    return 1;
}




int load_configuration_from_doc(xmlDocPtr doc, char *docname, experiment_total *exptotal);

int load_configuration_XML(char *docname, experiment_total *exptotal){
    xmlDocPtr doc = xmlParseFile((const char *) docname);
    if (doc == NULL ) printf("Document parsing failed. \n");
    return load_configuration_from_doc(doc, docname, exptotal);
}

/* Shared body of the former load_configuration_XML: given an already-parsed libxml
   document, populate exptotal. Reused by both the XML and JSON loaders (json_input.c
   converts JSON to an in-memory XML doc and calls here). */


int load_configuration_from_doc(xmlDocPtr doc, char *docname, experiment_total *exptotal){
    xmlNodePtr root,init_cur, cur;
    xmlChar *value;
    const char *name_experiment, *island, *cooperative;
    const char *method, *name, *parallelization, *problems;
    int exit1;
    int NPROC, id;

    id = exptotal->execution.idp;
    NPROC = exptotal->execution.NPROC;

    problems="problem";
    method="method";
    name="name";
    parallelization="parallelization";
    island="island";
    cooperative="cooperative";

    root = xmlDocGetRootElement(doc);
    if (root == NULL) {
        xmlFreeDoc(doc);
        printf("Document is Empty!!!\n");
        return 0;
    }    
    init_cur = root->xmlChildrenNode;

    /* BEFORE anything is read, so that an input with a typo AND a missing
       required field reports both -- every validator below exits on the first
       thing it finds. */
    warn_unknown_elements(root, "", (const char *) root->name);

    // EXTRACT TEST ELEMENTS
    extract_element_test(doc, &root, &exptotal->test);
    exptotal->execution.nameMatlab = (char *) malloc(100*sizeof(char));
    /* If the output directory in argv[2] has no '/' (e.g. `./bin cfg out`),
     * strchr returns NULL and this used to memmove from NULL+1: SIGSEGV BEFORE
     * validating any of the configuration, with RC=139 and no explanation. With
     * no slash, the name is the whole path. */
    {
        const char *barra = strchr(exptotal->test.output_graph, '/');
        const char *desde = barra ? barra + 1 : exptotal->test.output_graph;
        size_t n = strlen(desde);
        if (n > 99) n = 99;                 /* the buffer is 100 bytes */
        memmove(exptotal->execution.nameMatlab, desde, n);
        exptotal->execution.nameMatlab[n] = '\0';
    }
    exptotal->test.namexml = (const char*) docname;
    exptotal->test.init_repetition = 0;

       
    // EXTRACT METHOD ELEMENTS
    cur = extract_init_node(init_cur, method);
    if (cur != NULL) {
        exit1 = 0;
        value = NULL;
        /* `||` walked off the end: with no matching sibling, cur reached NULL
           while exit1 stayed 0, the condition held, and cur->name dereferenced
           NULL on the next pass. `&&` is what was meant -- keep looking while
           there are nodes AND it has not been found. */
        while (cur != NULL && exit1 == 0) {
            if ((!xmlStrcmp(cur->name, (const xmlChar *) method))) {
                value = xmlGetProp(cur, (const xmlChar *) name);
                exit1 = 1;
            }
            cur = cur->next;
        }
        /* A <method> with no name attribute leaves value at NULL and
         * strcmp(NULL,...) blows up. This is an ordinary configuration mistake,
         * so it is reported and exits with its own code instead of dying with
         * SIGSEGV. */
        if (value == NULL) {
            printf("\n*\tERROR: <method> has no name attribute. Use, for "
                   "instance, <method name=\"saCeSS\">.\n");
            exit(13);
        }
        if ((strcmp((const char *) value, "ScatterSearch")==0) || (strcmp((const char *) value, "CeSS") == 0) 
                ||  (strcmp((const char *) value, "saCeSS") == 0) ||  (strcmp((const char *) value, "aCeSS_dist") == 0) ||
                (strcmp((const char *) value, "eSSm") == 0 ) || (strcmp((const char *) value, "hyper") == 0 ) || 
		(strcmp((const char *) value, "saCDE") == 0) || (strcmp((const char *) value, "shade") == 0 ) ||
		(strcmp((const char *) value, "coshade") == 0)) {

            exptotal->methodScatterSearch = (experiment_method_ScatterSearch *) malloc(sizeof (experiment_method_ScatterSearch));
            extract_element_method_ScatterSearch(doc, &root, exptotal->methodScatterSearch);                        
            exptotal->methodDE=NULL;
            /* The buffer is the owner. Every branch below used to assign a
               literal over this pointer, leaking the 500 bytes and leaving the
               field aimed at read-only memory. */
            exptotal->methodScatterSearch->eSSversion = (char *) calloc(500, sizeof(char));
            
            if (strcmp((const char *) value, "ScatterSearch") == 0) {
                strcpy(exptotal->methodScatterSearch->eSSversion, "ScatterSearch");
                #ifdef MPI2
                fprintf(stderr, "%s\n", error31);
                exit(31);
                #endif
            } 
            else if (strcmp((const char *) value, "shade") == 0) {
                strcpy(exptotal->methodScatterSearch->eSSversion, "shade");
                #ifdef MPI2
                fprintf(stderr, "%s\n", error31);
                exit(31);
                #endif
            }
            else if (strcmp((const char *) value, "CeSS") == 0){
                strcpy(exptotal->methodScatterSearch->eSSversion, "CeSS");
                #ifndef MPI2
                fprintf(stderr, "%s\n", error32);
                exit(32);
                #endif        
                #ifndef OPENMP
                fprintf(stderr, "%s\n", error33);
                exit(33);                
                #endif
            }  
            else if (strcmp((const char *) value, "saCeSS") == 0){
                strcpy(exptotal->methodScatterSearch->eSSversion, "saCeSS");
                #ifndef MPI2
                fprintf(stderr, "%s\n", error32);
                exit(32);
                #endif    
                #ifndef OPENMP
                fprintf(stderr, "%s\n", error33);
                exit(33);                
                #endif
            }  
            else if (strcmp((const char *) value, "coshade") == 0){
                strcpy(exptotal->methodScatterSearch->eSSversion, "coshade");
                #ifndef MPI2
                fprintf(stderr, "%s\n", error32);
                exit(32);
                #endif
                #ifndef OPENMP
                fprintf(stderr, "%s\n", error33);
                exit(33);
                #endif
            }
            else if (strcmp((const char *) value, "saCDE") == 0){
                strcpy(exptotal->methodScatterSearch->eSSversion, "saCDE");
                #ifndef MPI2
                fprintf(stderr, "%s\n", error32);
                exit(32);
                #endif
                #ifndef OPENMP
                fprintf(stderr, "%s\n", error33);
                exit(33);
                #endif
            } 
            else if (strcmp((const char *) value, "hyper") == 0){
                strcpy(exptotal->methodScatterSearch->eSSversion, "hyper");
                #ifndef MPI2
                fprintf(stderr, "%s\n", error32);
                exit(32);
                #endif
                #ifndef OPENMP
                fprintf(stderr, "%s\n", error33);
                exit(33);
                #endif
            }          
            else if (strcmp((const char *) value, "aCeSS_dist") == 0){
                strcpy(exptotal->methodScatterSearch->eSSversion, "aCeSS_dist");
                #ifndef MPI2
                fprintf(stderr, "%s\n", error32);
                exit(32);
                #endif   
                #ifndef OPENMP
                fprintf(stderr, "%s\n", error33);
                exit(33);                
                #endif                
            }
            else if (strcmp((const char *) value, "eSSm") == 0){
                strcpy(exptotal->methodScatterSearch->eSSversion, "eSSm");
                #ifndef MPI2
                fprintf(stderr, "%s\n", error32);
                exit(32);
                #endif       
                #ifndef OPENMP
                fprintf(stderr, "%s\n", error33);
                exit(33);                
                #endif                
            } else {
                fprintf(stderr, "%s\n", error12);
                exit(12);        
            }

        }        
        /* NO FINAL ELSE HERE: a name outside the whitelist (a typo such as
         * "lshade" for "shade") fell straight through, leaving
         * methodScatterSearch at NULL, and the run then died in getnumversion
         * dereferencing it -- SIGSEGV with RC=139, before a single evaluation
         * and with nothing said about the method name. Same family as the
         * <method> with no name attribute just above. */
        else {
            fprintf(stderr, "%s\n", error12);
            exit(12);
        }

    } else {
        /* ERROR[29] is the code for this, and it lived inside
           extract_element_method_ScatterSearch -- which is only called when the
           block exists. This branch returned 0, which the callers report as
           " Error in load configuration" with exit 1: a message that names
           nothing, for a mistake the program has a number for. */
        fprintf(stderr, "%s\n", error29);
        exit(29);
    }

    /* fides.gn AND fidesc.gn ARE NOT LEGAL ON EVERY PROBLEM CLASS.
     *
     * It builds its Hessian as a scaled J^T*J, so it needs two things the
     * benchmark has to provide: a Jacobian, and a declared relation between the
     * cost and the residuals that fixes the scale (ls_gn.c). The classes with
     * neither -- customized, the four BBOB families, the matlab ones -- were
     * accepted here all the same, and the run then failed in silence: every
     * fides.gn evaluation found no Jacobian, warned ONCE per process, and
     * returned the point as non-evaluable. A local search that cannot improve
     * anything, for the whole campaign, with nothing in the log after that first
     * line. Same family of defect as ipopt being whitelisted while its dispatch
     * branch was commented out (see the note in the solver list above): an input
     * the program accepts and then quietly does not honour.
     *
     * bench.type is already parsed at this point -- extract_element_test runs
     * before the <method> block -- so the check is made here, before a single
     * evaluation.
     *
     * BOTH SLOTS ARE CHECKED. <solver> is the local search eSS runs during the
     * optimisation and <finish> the one it runs on the final solution;
     * localsolver.f90 dispatches them through the same table, so a fides.gn in
     * <finish> hits exactly the same wall.
     *
     * fidesc.gn (fidesc, the C translation of fides 0.8.2, callfidesc_ mode 1)
     * builds the same Gauss-Newton matrix with the same ls_gn.c convention and
     * gets the same refusal, pointing at its own BFGS twin, fidesc. The roulette
     * pair <local_solvers> is NOT checked, for either name: a gap older than
     * fidesc, which the fidesc integration left as it was. */
    if (exptotal->methodScatterSearch != NULL &&
        exptotal->methodScatterSearch->loptions != NULL &&
        ls_gn_convention(exptotal->test.bench.type) == GN_NONE) {
        const local_options *lo = exptotal->methodScatterSearch->loptions;
        const char *slot = NULL, *gn = NULL;

        if (lo->solver != NULL &&
            (strcmp(lo->solver, "fides.gn") == 0 || strcmp(lo->solver, "fidesc.gn") == 0)) {
            slot = "<solver>";
            gn = lo->solver;
        } else if (lo->finish != NULL &&
                   (strcmp(lo->finish, "fides.gn") == 0 || strcmp(lo->finish, "fidesc.gn") == 0)) {
            slot = "<finish>";
            gn = lo->finish;
        }

        if (slot != NULL) {
            /* The BFGS twin of each: the same engine without the ".gn". */
            const char *bfgs = (strcmp(gn, "fidesc.gn") == 0) ? "fidesc" : "fides";
            fprintf(stderr, "%s\n*\t           %s says %s but typebench is "
                    "\"%s\", which exposes no residuals. Use '%s': it approximates "
                    "the Hessian with BFGS and needs only the gradient.\n",
                    error47, slot, gn,
                    exptotal->test.bench.type ? exptotal->test.bench.type : "(null)", bfgs);
            exit(47);
        }
    }

    // EXTRACT PARALLELIZATION ELEMENTS        
    cur = extract_init_node(init_cur, parallelization);

#if  defined(OPENMP) || defined(MPI2)
    if (cur != NULL) {
        exit1 = 0;
        
        /* `||` walked off the end: with no matching sibling, cur reached NULL
           while exit1 stayed 0, the condition held, and cur->name dereferenced
           NULL on the next pass. `&&` is what was meant -- keep looking while
           there are nodes AND it has not been found. */
        while (cur != NULL && exit1 == 0) {
            if ((!xmlStrcmp(cur->name, (const xmlChar *) parallelization))) {
                value = xmlGetProp(cur, (const xmlChar *) name);
                exit1 = 1;
            }
            cur = cur->next;
        }
        /* A <parallelization> with no name attribute leaves value at NULL --
           or, once the sibling loop above was corrected, at whatever the
           <method> block left behind -- and strcmp(NULL, ...) blows up. Same
           family as the <method> without name. Reported, not crashed. */
        if (value == NULL) {
            printf("\n*\tERROR: <parallelization> has no name attribute. Use, "
                   "for instance, <parallelization name=\"cooperative\">.\n");
            exit(13);
        }
        if (strcmp((const char *) value, island) == 0 
                ||
                strcmp((const char *) value, cooperative) == 0) {
            exptotal->par_st = (parallelization_strategy *) malloc(sizeof(parallelization_strategy));
            
            if (strcmp((const char *) value, island) == 0) exptotal->par_st->type=(char *) island;
            else if (strcmp((const char *) value, cooperative) == 0) exptotal->par_st->type=(char *) cooperative;
            
            extract_element_parallelization(doc, &root, exptotal->par_st);
            
            exptotal->par_st->NPROC = NPROC;
                #if OPENMP
            #pragma omp parallel shared(NPROC) 
            {       
                exptotal->par_st->NPROC_OPENMP =  omp_get_max_threads();
            }
    #endif
        }
        else {
            fprintf(stderr, "%s\n", error9);
            exit(9);
        }
    } else {
        fprintf(stderr, "%s\n", error27);
        exit(27);
    }
    #else
        exptotal->par_st = NULL;
    #endif


    // EXTRACT ELEMENT PROBLEM  
    cur = extract_init_node(init_cur, problems);
    if (cur != NULL) {
            extract_element_problem(doc, &root, exptotal,  &exptotal->test);

            /* MISQP IS A MIXED-INTEGER SOLVER, and the library says so: the
             * MISQP user's guide requires NINT + NBIN > 0, and the whole of
             * what it adds over an SQP is the branching over the integer
             * coordinates. With <int_var> and <bin_var> both 0 it is handed a
             * purely continuous problem, outside the contract it documents:
             * it returns answers (round 1 smoked it on VEP P1, dim 85,
             * int_var 0), but nothing about them is warranted by the library.
             *
             * A WARNING and not an error, deliberately. Round 6 ran exactly
             * this configuration on purpose -- misqp on the continuous
             * constraints template -- and rejecting the input would have
             * thrown that campaign away. The reader is told; the run goes
             * ahead.
             *
             * Both slots, like the fides.gn check above: <solver> is the local
             * search during the optimisation and <finish> the final polish,
             * and localsolver.f90 dispatches them through the same table. The
             * comparison is a 5-character prefix because that is what the
             * dispatch itself uses (solver(1:5) .EQ. 'misqp').
             *
             * Inside this branch, not after it: with no <problem> element at
             * all, int_var and bin_var were never read and testing them would
             * warn about a number nobody wrote.
             */
            if (exptotal->methodScatterSearch != NULL &&
                exptotal->methodScatterSearch->loptions != NULL &&
                exptotal->test.int_var + exptotal->test.bin_var == 0) {
                const local_options *lo = exptotal->methodScatterSearch->loptions;
                const char *slot = NULL;

                if (lo->solver != NULL && strncmp(lo->solver, "misqp", 5) == 0)
                    slot = "<solver>";
                else if (lo->finish != NULL && strncmp(lo->finish, "misqp", 5) == 0)
                    slot = "<finish>";

                if (slot != NULL) {
                    fprintf(stderr,
                            "WARNING: %s says misqp, but <int_var> + <bin_var> is 0. MISQP is a "
                            "mixed-integer solver: its user's guide requires NINT + NBIN > 0, and "
                            "on a purely continuous problem it is being used outside the contract "
                            "the library documents. The run continues. Use dhc, nl2sol, nlopt.* or "
                            "fides for a continuous problem, or declare the integer and binary "
                            "coordinates in <problem>.\n",
                            slot);
                    fflush(stderr);
                }
            }
    } else {
        /* The same shape as the <method> branch: ERROR[34] sat inside
           extract_element_problem, which only runs when the block exists, so an
           input with no <problem> parsed with rc 0 -- dim 0, no bounds -- and
           died later in whichever setup first read the bounds. Every family reads
           them: AMIGO and PEtab take the dimension from their .so, but the
           sampling space and the methods take the bounds from here. */
        fprintf(stderr, "%s\n", error34);
        exit(34);
    }
    xmlFree(value);

    /* Freed here, not left to the process exit. Only the "document is
       empty" path ever released it, and that is the path that does not
       happen. Safe: every value taken out of the tree is a fresh copy --
       see extract_element_uniq -- so nothing outside still points into
       it, and both loaders, XML and JSON, hand the document over without
       freeing it themselves. */
    xmlFreeDoc(doc);

    return 1;
    
}










