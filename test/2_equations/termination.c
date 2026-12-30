#include "../test.h"
#include "equations.h"
#include "mesh.h"
#include "simulation.h"
#include "teal.h"

static double timestep(const void *primitive, const double *property, double volume,
                       Vector projection)
{
    return 1;
}

int main(int argc, char **argv)
{
    teal_init(&argc, &argv);

    Vector min_coord = {0, 0, 0};
    Vector max_coord = {1, 1, 1};
    Triple num_cells = {8, 8, 8};
    Triple periodic = {1, 1, 1};
    Mesh *mesh = mesh_create(min_coord, max_coord, num_cells, periodic);
    mesh_generate(mesh);

    const char *name[] = {"energy total", "energy", "momentum total", "momentum"};
    Equations *eqns = equations_create(mesh, "test", timestep, 0, 0, 0);
    equations_create_conserved(eqns, name, (int[]){1, 1, 3, 3}, 0, 4);
    equations_set_space_order(eqns, 1);

    Simulation *sim = simulation_create(eqns, "");

    simulation_set_termination(sim, "maximum", 1);
    test(sim->termination.variable == -1);

    simulation_set_termination(sim, "energy total", 1);
    test(sim->termination.variable == 0);

    simulation_set_termination(sim, "energy", 1);
    test(sim->termination.variable == 1);

    simulation_set_termination(sim, "momentum total-z", 1);
    test(sim->termination.variable == 4);

    simulation_set_termination(sim, "momentum-x", 1);
    test(sim->termination.variable == 5);

    simulation_set_termination(sim, "momentum-z", 1);
    test(sim->termination.variable == 7);

    simulation_destroy(sim);
    equations_destroy(eqns);
    mesh_destroy(mesh);

    teal_deinit();
}
