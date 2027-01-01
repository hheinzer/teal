#pragma once

#include <stddef.h>

#define sq(val) ((val) * (val))
#define cb(val) ((val) * (val) * (val))

typedef struct {
    int left, right;
} Pair;

typedef struct {
    int x, y, z;
} Triple;

typedef struct {
    int *off, *idx;  // compressed sparse row, `idx[off[i]]` to `idx[off[i + 1] - 1]`
} Graph;

typedef char String[128];

typedef int Compare(const void *lhs, const void *rhs);

Compare compare_int, compare_long, compare_double;

// Return true if `lhs == rhs` within a relative tolerance of 1e-5 or an absolute
// tolerance of 1e-8.
int is_close(double lhs, double rhs);

// Copy `num * size` bytes from `src` to `dst`; the arrays must not overlap.
void *copy(void *dst, const void *src, int num, size_t size);

// Move `num * size` bytes from `src` to `dst`; the arrays may overlap.
void *move(void *dst, const void *src, int num, size_t size);

// Sort array elements in-place using compare.
void sort(void *base, int num, size_t size, Compare *compare);

// Sort and remove duplicate array elements; returns new element count.
int unique(void *base, int num, size_t size, Compare *compare);

// Binary search for `key` in a sorted array; returns pointer to match or `0`.
void *search(const void *key, const void *base, int num, size_t size, Compare *compare);

// Binary search for the bucket index of `key` in a sorted array; returns `i` such that
// `base[i] <= key < base[i + 1]`, `-1` if `key < base[0]`, `num` if `key >= base[num]`,
// or `-2` if `num == 0`. The `base` array must have a minimum length of `num + 1`.
int digitize(const void *key, const void *base, int num, size_t size, Compare *compare);
