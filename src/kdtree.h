#pragma once

#include "vector.h"

typedef struct kdtree Kdtree;

// Build a KD-tree over `num` points; the points are not copied and must outlive the
// tree.
Kdtree *kdtree_init(const Vector *point, int num);

// Free all memory associated with the tree.
void kdtree_deinit(Kdtree *self);

// Copy up to `cap` nearest point indices into `index`, closest first; returns number
// copied.
int kdtree_nearest(const Kdtree *self, Vector point, int *index, int cap);
