#include <math.h>

#include "mesh.h"
#include "teal.h"

static void modify(Vector *coord)
{
    double a = 0.05, b = 2 * M_PI;
    double shift = a * sin(b * coord->x) * sin(b * coord->y) * sin(b * coord->z);
    coord->x += shift;
    coord->y += shift;
    coord->z -= shift;
}

int main(int argc, char **argv)
{
    teal_init(&argc, &argv);

    Vector min_coord = {0, 0, 0};
    Vector max_coord = {1, 1, 1};
    Triple num_cells = {8, 8, 8};
    Triple periodic = {0, 0, 0};
    Mesh *mesh = mesh_create(min_coord, max_coord, num_cells, periodic);
    mesh_modify(mesh, modify);
    mesh_generate(mesh);
    mesh_validate(mesh);

    mesh_destroy(mesh);

    teal_deinit();
}
