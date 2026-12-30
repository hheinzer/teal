#include <math.h>

#include "../test.h"
#include "euler.h"
#include "mesh.h"
#include "sync.h"
#include "teal.h"
#include "utils.h"

static void modify(Vector *coord)
{
    coord->y += 0.2 * (1 - coord->y) * sin(M_PI * coord->x);
}

int main(int argc, char **argv)
{
    teal_init(&argc, &argv);

    Vector min_coord = {0, 0, 0};
    Vector max_coord = {1, 1, 1};
    Triple num_cells = {32, 32, 0};
    Triple periodic = {0, 0, 0};
    Mesh *mesh = mesh_create(min_coord, max_coord, num_cells, periodic);
    mesh_modify(mesh, modify);
    mesh_generate(mesh);

    EulerPrimitive farfield = {
        .density = 1.4, .velocity = {.x = 0.5, .y = 0.1}, .pressure = 1};

    Equations *eqns = euler_create(mesh);
    equations_set_boundary_condition(eqns, "left", "farfield", 0, &farfield);
    equations_set_boundary_condition(eqns, "right", "farfield", 0, &farfield);
    equations_set_boundary_condition(eqns, "bottom", "farfield", 0, &farfield);
    equations_set_boundary_condition(eqns, "top", "farfield", 0, &farfield);
    equations_set_initial_condition(eqns, "domain", 0, &farfield);

    Simulation *sim = simulation_create(eqns, "");
    simulation_set_max_iter(sim, 10);
    simulation_set_advance(sim, "implicit euler", 100, 0);
    simulation_run(sim);

    EulerPrimitive *primitive = eqns->primitive.data;

    double error = 0;
    for (int i = 0; i < mesh->cells.num_inner; i++) {
        error += fabs(primitive[i].density - farfield.density);
        error += vector_norm(vector_sub(primitive[i].velocity, farfield.velocity));
        error += fabs(primitive[i].pressure - farfield.pressure);
    }
    sync_sum(&error, 1, MPI_DOUBLE);
    test(is_close(error, 0));

    simulation_destroy(sim);
    equations_destroy(eqns);
    mesh_destroy(mesh);

    teal_deinit();
}
