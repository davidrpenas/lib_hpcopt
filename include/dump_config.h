/*
 * File:   dump_config.h
 * Brief:  --dump-config mode: print the fully parsed configuration and exit.
 *
 * The parity work between the classic XML input and its JSON twin needs a way
 * to compare two inputs without running them. This is it: the configuration is
 * parsed by the very same loader the program uses, and what ends up in
 * experiment_total is printed as sorted key=value lines. Two inputs are
 * equivalent when their dumps are identical, and `diff` says exactly which
 * field is not.
 */

#ifndef DUMP_CONFIG_H
#define	DUMP_CONFIG_H

#ifdef	__cplusplus
extern "C" {
#endif

#include <stdio.h>

/* Parse input_path (.json goes to the JSON loader, anything else to the XML
 * one, exactly as create_expetiment_struct decides it) and write the parsed
 * configuration to `out` -- one key=value per line, sorted by key.
 *
 * Returns 0 on success, 1 when the loader reports a failure it did not itself
 * exit on, and 2 when input_path is NULL -- a usage error, not an input error,
 * which is why it does not share the loader's 1. It does NOT return on a
 * configuration the validator rejects: the parser calls exit(nn) with its own
 * ERROR[nn] code and the dump inherits that, which is the point -- an input the
 * program would refuse must not be reported here as a configuration.
 *
 * `out` may be NULL, in which case stdout is used.
 *
 * The success path does NOT free the configuration it loaded: the
 * experiment_total, the two 1000-byte output path buffers it hands the loader,
 * and the copy of input_path that libxml2 keeps in test.namexml all stay
 * allocated until the process leaves. That is deliberate and it is why this
 * function is only safe as the one-shot CLI mode it was written for -- the
 * dispatch in main_file.c exits on its return. Calling it in a loop leaks the
 * whole configuration on every call; there is no destroy_experiment_total to
 * call, which is the real reason.
 */
int run_dump_config(const char *input_path, FILE *out);

#ifdef	__cplusplus
}
#endif

#endif	/* DUMP_CONFIG_H */
