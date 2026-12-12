#ifdef STRUCTURE_PARALLELTESTBED_H
        #include <structure_paralleltestbed.h>
#endif

int openhdf5solutions_(void *, double *, int *, int *);


int load_configuration_XML(char *, experiment_total *);

/* JSON input support (mirrors XML). Defined in json_input.c; both funnel into
   load_configuration_from_doc(), the shared body of the former load_configuration_XML. */
int load_configuration_JSON(char *, experiment_total *);

/* Which of the two loaders an input file belongs to: the extension without
   regard to case, and failing that the first byte that is not whitespace.
   Defined in json_input.c. Every caller that chooses a loader calls THIS -- the
   run does, and so does --dump-config, which used to hold a copy of the test
   and drifted away from it. */
int input_is_json(const char *path);

/* Frees the strings extract_element_uniq handed out during the parse. Call it
   once the configuration has been read; nothing outside the parse keeps them. */
void input_release_scratch(void);

/* Whether the XML walk reports elements that are not in the grammar
   ("WARNING: unknown element <x> in <y> ignored", on stderr). On by default.
   The JSON front end turns it off around its call into
   load_configuration_from_doc: it has already reported the same fields as KEYS,
   with the paths spelled as the JSON writes them, and the generated XML would
   otherwise name them a second time in a spelling the author never wrote.
   Defined in input_module.c. */
void input_set_unknown_warnings(int enabled);