#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include "analysis.h"
#include "euler.h"

static double wrap(double x, double xmin, double xmax)
{
    return (x >= 0 ? xmin : xmax) + fmod(x, xmax - xmin);
}

static void exact(void *primitive_, const double *property, Vector center, double time,
                  const void *context)
{
    EulerPrimitive *primitive = primitive_;
    double gamma = property[EULER_HEAT_CAPACITY_RATIO];
    Vector position = {.x = 5, .y = 5}, velocity = {.x = 1, .y = 1};
    double vortex_strength = 5;
    double dx = wrap(center.x - (velocity.x * time), 0, 10) - position.x;
    double dy = wrap(center.y - (velocity.y * time), 0, 10) - position.y;
    double r2 = (dx * dx) + (dy * dy);
    primitive->density = pow(
        1 - ((gamma - 1) * sq(vortex_strength) / (8 * gamma * sq(M_PI)) * exp(1 - r2)),
        1 / (gamma - 1));
    primitive->velocity.x =
        velocity.x - (vortex_strength / (2 * M_PI) * exp((1 - r2) / 2) * dy);
    primitive->velocity.y =
        velocity.y + (vortex_strength / (2 * M_PI) * exp((1 - r2) / 2) * dx);
    primitive->velocity.z = 0;
    primitive->pressure = pow(primitive->density, gamma);
}

int main(int argc, char **argv)
{
    teal_init(&argc, &argv);

    int num = (argc > 1) ? (int)strtol(argv[1], 0, 10) : 256;

    Vector min_coord = {.x = 0, .y = 0};
    Vector max_coord = {.x = 10, .y = 10};
    Triple num_cells = {.x = num, .y = num};
    Triple periodic = {.x = 1, .y = 1};
    Mesh *mesh = mesh_create(min_coord, max_coord, num_cells, periodic);
    mesh_generate(mesh);
    mesh_summary(mesh);

    Equations *eqns = euler_create(mesh);
    equations_create_reference(eqns, exact);
    equations_set_initial_condition(eqns, "domain", exact, 0);
    equations_summary(eqns);

    String prefix;
    sprintf(prefix, "%s_%d", argv[0], num);

    Simulation *sim = simulation_create(eqns, prefix);
    simulation_set_max_time(sim, 10);
    simulation_set_out_time(sim, 1);
    simulation_summary(sim);

    double time = simulation_run(sim);
    analysis_error(sim, time, 0);

    simulation_destroy(sim);
    equations_destroy(eqns);
    mesh_destroy(mesh);

    teal_deinit();
}
