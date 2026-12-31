#include "../test.h"
#include "euler.h"
#include "mesh.h"
#include "teal.h"
#include "utils.h"

static int num_calls = 0;
static double last_time = -1;

static void monitor(const Simulation *sim, double time)
{
    EulerPrimitive average;
    equations_average(sim->eqns, "domain", sim->eqns->primitive.data, &average);
    test(is_close(average.density, 1.4));
    test(time > last_time);
    num_calls += 1;
    last_time = time;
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

    Simulation *sim = simulation_create(eqns, "");
    simulation_set_max_iter(sim, 8);
    simulation_set_monitor(sim, monitor, 4);
    double time = simulation_run(sim);
    test(num_calls == 3);
    test(is_close(last_time, time));

    simulation_destroy(sim);
    equations_destroy(eqns);
    mesh_destroy(mesh);

    teal_deinit();
}
