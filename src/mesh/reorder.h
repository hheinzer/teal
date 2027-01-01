#pragma once

#include "mesh.h"

// Reorder the nodes in `[beg, end)`; node `beg + i` moves to `beg + map[i]`.
void mesh_reorder_nodes(Mesh *mesh, const int *map, int beg, int end);

// Reorder the cells in `[beg, end)`; cell `beg + i` moves to `beg + map[i]`.
void mesh_reorder_cells(Mesh *mesh, const int *map, int beg, int end);
