#include "../test.h"
#include "mesh.h"
#include "sync.h"
#include "teal.h"
#include "utils.h"

static double test_weight(double length)
{
    Vector min_coord = {0, 0, 0};
    Vector max_coord = {length, length, length};
    Triple num_cells = {16, 16, 16};
    Triple periodic = {0, 0, 0};
    Mesh *mesh = mesh_create(min_coord, max_coord, num_cells, periodic);
    mesh_generate(mesh);
    mesh_validate(mesh);

    double weight = 0;
    for (int i = 0; i < mesh->faces.num_inner; i++) {
        weight += vector_norm(mesh->faces.weight[i].left);
        weight += vector_norm(mesh->faces.weight[i].right);
    }
    sync_sum(&weight, 1, MPI_DOUBLE);

    mesh_destroy(mesh);
    return weight * length;
}

int main(int argc, char **argv)
{
    teal_init(&argc, &argv);

    double weight = test_weight(1);
    double weight_tiny = test_weight(1e-9);
    test(weight > 0);
    test(is_close(weight_tiny, weight));

    teal_deinit();
}
