/*
 * Line reader of the output layer, a thin wrapper over POSIX getline(3).
 * See include/output/read_a_file_line_by_line.h for the contract.
 */
#ifndef _POSIX_C_SOURCE
#define _POSIX_C_SOURCE 200809L	/* getline */
#endif

#include <limits.h>
#include <stdio.h>
#include <stdlib.h>
#include <sys/types.h>
#include <read_a_file_line_by_line.h>

void
lr_init(struct line_reader *lr, FILE *f)
{
	lr->f = f;
	lr->buf = NULL;
	lr->cap = 0;
}

char *
next_line(struct line_reader *lr, int *len)
{
	ssize_t n;

	*len = 0;
	/* getline grows lr->buf as needed (it allocates it on the first call,
	   when it is NULL) and always NUL-terminates what it read. It returns
	   -1 both at end of file and on error; the stream's flags say which. */
	n = getline(&lr->buf, &lr->cap, lr->f);
	if (n <= 0 || n > INT_MAX)
		return NULL;
	*len = (int) n;
	return lr->buf;
}

void
lr_free(struct line_reader *lr)
{
	free(lr->buf);
	lr->buf = NULL;
	lr->cap = 0;
}
