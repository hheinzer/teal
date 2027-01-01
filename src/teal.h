#pragma once

#include <stddef.h>

#define M_PI 3.14159265358979323846

extern struct teal {
    int quiet;
    int verbose;
    int partitioned;
    const char *restart;
} teal;

// Initialize teal and remove its command line options from the arguments; call once at
// program begin.
void teal_init(int *argc, char ***argv);

// Finalize teal; call once at program end.
void teal_deinit(void);

// Finalize teal and exit with a status code; call on all ranks.
void teal_exit(int status) __attribute__((noreturn));

// Print a formatted line from rank 0 to `stdout`.
void teal_print(const char *fmt, ...) __attribute__((format(printf, 1, 2)));

// Print a formatted line from any rank to `stdout`; only active with the option `-v`.
void teal_verbose(const char *fmt, ...) __attribute__((format(printf, 1, 2)));

// Print a formatted line from any rank to `stderr` and abort teal on all ranks.
void teal_error(const char *fmt, ...) __attribute__((format(printf, 1, 2), noreturn));

// Allocate `num * size` zero-initialized bytes; returns `0` if `num == 0`.
void *teal_calloc(int num, size_t size) __attribute__((malloc));

// Reallocate `num * size` bytes, preserving existing contents; added bytes are not
// initialized.
void *teal_realloc(void *ptr, int num, size_t size);

// Free memory allocated with `teal_calloc` or `teal_realloc`.
void teal_free(void *ptr);

// Return the index of the first output file after a restart, or zero without a restart.
int teal_restart_index(void);
