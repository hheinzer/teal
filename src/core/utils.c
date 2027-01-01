#include "utils.h"

#include <assert.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

int compare_int(const void *a_, const void *b_)
{
    const int *a = a_;
    const int *b = b_;
    return (*a > *b) - (*a < *b);
}

int compare_long(const void *a_, const void *b_)
{
    const long *a = a_;
    const long *b = b_;
    return (*a > *b) - (*a < *b);
}

int compare_double(const void *a_, const void *b_)
{
    const double *a = a_;
    const double *b = b_;
    return isgreater(*a, *b) - isless(*a, *b);
}

int is_close(double a, double b)
{
    static const double abs_tol = 1e-8;
    static const double rel_tol = 1e-5;
    return islessequal(fabs(a - b), fmax(abs_tol, rel_tol * fmax(fabs(a), fabs(b))));
}

void *copy(void *dst, const void *src, int num, size_t size)
{
    assert(((dst && src) || num == 0) && num >= 0 && size > 0);
    if (num == 0) {
        return 0;
    }
    return memcpy(dst, src, num * size);
}

void *move(void *dst, const void *src, int num, size_t size)
{
    assert(((dst && src) || num == 0) && num >= 0 && size > 0);
    if (num == 0) {
        return 0;
    }
    return memmove(dst, src, num * size);
}

void sort(void *base, int num, size_t size, Compare *compare)
{
    assert((base || num == 0) && num >= 0 && size > 0 && compare);
    if (num <= 1) {
        return;
    }
    qsort(base, num, size, compare);
}

int unique(void *base_, int num_, size_t size, Compare *compare)
{
    assert((base_ || num_ == 0) && num_ >= 0 && size > 0 && compare);

    if (num_ <= 1) {
        return num_;
    }

    qsort(base_, num_, size, compare);

    char (*base)[size] = base_;

    int num = 1;
    for (int i = 1; i < num_; i++) {
        if (compare(base[i], base[num - 1]) != 0) {
            if (num != i) {
                memcpy(base[num], base[i], size);
            }
            num += 1;
        }
    }

    return num;
}

void *search(const void *key, const void *base, int num, size_t size, Compare *compare)
{
    assert(key && (base || num == 0) && num >= 0 && size > 0 && compare);
    if (num == 0) {
        return 0;
    }
    return bsearch(key, base, num, size, compare);
}

int digitize(const void *key, const void *base_, int num, size_t size, Compare *compare)
{
    assert(key && (base_ || num == 0) && num >= 0 && size > 0 && compare);

    if (num == 0) {
        return -2;
    }

    const char (*base)[size] = base_;

    if (compare(key, base[0]) < 0) {
        return -1;
    }

    if (compare(key, base[1]) < 0) {
        return 0;
    }

    if (compare(key, base[num]) >= 0) {
        return num;
    }

    int left = 1;
    int right = num;
    while (left < right) {
        int middle = left + ((right - left) / 2);
        if (compare(base[middle], key) <= 0) {
            left = middle + 1;
        }
        else {
            right = middle;
        }
    }

    return left - 1;
}
