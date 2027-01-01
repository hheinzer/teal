#pragma once

#include "matrix.h"
#include "utils.h"
#include "vector.h"

enum MeshLimits {
    MAX_CELL_NODES = 8,
    MAX_CELL_FACES = 6,
    MAX_FACE_NODES = 4,
};

// Nodes `[0, num_inner)` belong to this rank, the others to neighboring ranks.
typedef struct {
    int num;
    int num_inner;
    long *global;
    Vector *coord;
} MeshNodes;

// Cells are sorted into inner cells `[0, num_inner)`, and ghost cells of boundaries
// `[num_inner, off_boundary)`, periodic sides `[off_boundary, off_periodic)`, and
// neighboring ranks `[off_periodic, num)`.
typedef struct {
    int num;
    int num_inner;
    int off_boundary;
    int off_periodic;
    Graph node;
    Graph cell;
    double *volume, sum_volume;
    Vector *center;
    Vector *projection;
    Vector *offset;
} MeshCells;

// Faces are sorted into inner faces `[0, num_inner)`, boundary faces `[num_inner,
// off_boundary)`, and faces to periodic or neighboring cells `[off_boundary, num)`.
typedef struct {
    int num;
    int num_inner;
    int off_boundary;
    Graph node;
    Pair *cell_idx;
    double *area;
    Vector *center;
    Matrix *basis;
    VectorPair *weight;
    VectorPair *offset;
    VectorNorm *correction;
} MeshFaces;

// Entities are sorted into inner entities `[0, num_inner)`, boundaries `[num_inner,
// off_boundary)`, and periodic sides `[off_boundary, num)`.
typedef struct {
    int num;
    int num_inner;
    int off_boundary;
    String *name;
    int *cell_off;
    int *face_off;
    double *volume;
    Matrix *rotation;
    Vector *translation;
} MeshEntities;

typedef struct {
    int num;
    int (*tag)[2];
    int *rank;
    int *recv_off;
    Graph send;
} MeshNeighbors;

typedef struct {
    MeshNodes nodes;
    MeshCells cells;
    MeshFaces faces;
    MeshEntities entities;
    MeshNeighbors neighbors;
} Mesh;

// Create a distributed Cartesian mesh with optional per-axis periodicity. The cells
// form the entity "domain", the sides are "left", "right", "bottom", "top", "back", and
// "front"; directions with a single cell must come last and have no sides.
Mesh *mesh_create(Vector min_coord, Vector max_coord, Triple num_cells,
                  Triple periodic);

// Read and partition a Gmsh mesh (`.msh`, format 4.2) from disk.
Mesh *mesh_read(const char *fname);

// Modify all node coordinates; call before `mesh_generate`.
void mesh_modify(Mesh *mesh, void (*modify)(Vector *coord));

// Split an entity by a plane through `root` with normal `normal`; the part behind the
// plane gets the suffix "-a", the part in front "-b". Call before `mesh_generate`.
void mesh_split(Mesh *mesh, const char *entity, Vector root, Vector normal);

// Return the index of an inner entity or a boundary by name; aborts if it does not
// exist.
int mesh_entity_index(const Mesh *mesh, const char *entity);

// Generate derived connectivity/geometry fields; call before creating equations.
void mesh_generate(Mesh *mesh);

// Validate the consistency of a generated mesh; aborts on the first error.
void mesh_validate(const Mesh *mesh);

// Print a global mesh summary.
void mesh_summary(const Mesh *mesh);

// Write mesh and derived data to `<prefix>_<index>_mesh.hdf`, where the index is zero
// without a restart.
void mesh_write(const Mesh *mesh, const char *prefix);

// Release all mesh resources.
void mesh_destroy(Mesh *mesh);
