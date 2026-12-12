#ifndef READ_A_FILE_LINE_BY_LINE_H
#define READ_A_FILE_LINE_BY_LINE_H

#include <stdio.h>
#include <stdlib.h>
#include <stddef.h>

/*
 * A line reader for the output layer: it hands out the lines of an open
 * stream one at a time, in a buffer it owns and reuses. Callers treat the
 * structure as opaque.
 */
struct line_reader {
	FILE	*f;	/* the stream; the caller opens and closes it */
	char	*buf;	/* the current line, NUL-terminated; NULL before the first */
	size_t	 cap;	/* bytes allocated for buf */
};

/* Sets up _lr_ to read the stream _f_. Allocates nothing. */
void
lr_init(struct line_reader *lr, FILE *f);

/*
 * Returns the next line of the stream, newline included if the stream has
 * one, always NUL-terminated, and stores its length in bytes (newline
 * included, terminator excluded) in *len. The pointer belongs to _lr_ and is
 * valid until the next next_line() or lr_free() on the same reader.
 *
 * Returns NULL, with *len set to 0, at end of file and on a read or memory
 * error; the caller tells them apart with feof()/ferror() on the stream.
 */
char *
next_line(struct line_reader *lr, int *len);

/* Releases the buffer of _lr_. The stream is left open. */
void
lr_free(struct line_reader *lr);

#endif
