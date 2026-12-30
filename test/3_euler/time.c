#include <stdio.h>

#include "../test.h"
#include "euler.h"
#include "mesh.h"
#include "teal.h"
#include "utils.h"

int main(int argc, char **argv)
{
    teal_init(&argc, &argv);

    Vector min_coord = {0, 0, 0};
    Vector max_coord = {1, 1, 1};
    Triple num_cells = {16, 16, 0};
    Triple periodic = {1, 1, 0};
    Mesh *mesh = mesh_create(min_coord, max_coord, num_cells, periodic);
    mesh_generate(mesh);

    EulerPrimitive uniform = {.density = 1.4, .velocity = {.x = 1}, .pressure = 1};

    Equations *eqns = euler_create(mesh);
    equations_set_initial_condition(eqns, "domain", 0, &uniform);

    Simulation *sim = simulation_create(eqns, "");

    simulation_set_max_time(sim, 1e-9);
    double time = simulation_run(sim);
    test(is_close(time / 1e-9, 1));

    char fname[256];
    sprintf(fname, "%s_00000.hdf", argv[0]);
    mesh_write(mesh, argv[0]);
    equations_write(eqns, argv[0], 1000, 0);

    teal.restart = fname;
    simulation_set_max_time(sim, 1000.001);
    time = simulation_run(sim);
    test(is_close((time - 1000) / 0.001, 1));

    simulation_destroy(sim);
    equations_destroy(eqns);
    mesh_destroy(mesh);

    teal_deinit();
}
