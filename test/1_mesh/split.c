#include "../test.h"
#include "mesh.h"
#include "teal.h"

int main(int argc, char **argv)
{
    teal_init(&argc, &argv);

    Vector min_coord = {0, 0, 0};
    Vector max_coord = {1, 1, 1};
    Triple num_cells = {16, 16, 16};
    Triple periodic = {1, 1, 1};
    Mesh *mesh = mesh_create(min_coord, max_coord, num_cells, periodic);

    Vector root = {.x = 0.25};
    Vector normal = {.x = 1};
    mesh_split(mesh, "domain", root, normal);
    mesh_generate(mesh);
    mesh_validate(mesh);

    int *cell_off = mesh->entities.cell_off;
    Vector *center = mesh->cells.center;

    test(mesh->entities.num_inner == 2);
    for (int i = cell_off[0]; i < cell_off[1]; i++) {
        test(center[i].x < root.x);
    }
    for (int i = cell_off[1]; i < cell_off[2]; i++) {
        test(center[i].x > root.x);
    }

    mesh_destroy(mesh);

    teal_deinit();
}
