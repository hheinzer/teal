#include <stdio.h>

#include "../test.h"
#include "euler.h"
#include "mesh.h"
#include "teal.h"
#include "utils.h"

static double test_output(const Equations *eqns, const char *prefix, int index)
{
    char fname[256];
    sprintf(fname, "%s_%05d.hdf", prefix, index);

    double time;
    equations_read(eqns, fname, &time);
    return time;
}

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

    Simulation *sim = simulation_create(eqns, argv[0]);
    simulation_set_max_time(sim, 0.5);
    simulation_set_out_time(sim, 0.25);
    simulation_set_out_iter(sim, 10);
    simulation_run(sim);

    double time1 = test_output(eqns, argv[0], 1);
    double time2 = test_output(eqns, argv[0], 2);
    double time3 = test_output(eqns, argv[0], 3);
    double time4 = test_output(eqns, argv[0], 4);
    test(0 < time1 && time1 < 0.25);
    test(is_close(time2, 0.25));
    test(0.25 < time3 && time3 < 0.5);
    test(is_close(time4, 0.5));

    simulation_destroy(sim);
    equations_destroy(eqns);
    mesh_destroy(mesh);

    teal_deinit();
}
