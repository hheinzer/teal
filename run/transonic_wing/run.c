#include <math.h>

#include "analysis.h"
#include "euler.h"

static const double mach = 0.8395, alpha = 3.06 * M_PI / 180;

int main(int argc, char **argv)
{
    teal_init(&argc, &argv);

    Mesh *mesh = mesh_read("run/transonic_wing/mesh.msh");
    mesh_generate(mesh);
    mesh_summary(mesh);

    EulerPrimitive farfield = {
        .density = 1,
        .velocity = {.x = cos(alpha), .y = sin(alpha)},
        .pressure = 1 / (1.4 * sq(mach)),
    };

    Equations *eqns = euler_create(mesh);
    equations_set_boundary_condition(eqns, "wing", "slipwall", 0, 0);
    equations_set_boundary_condition(eqns, "symmetry", "symmetry", 0, 0);
    equations_set_boundary_condition(eqns, "farfield", "farfield", 0, &farfield);
    equations_set_initial_condition(eqns, "domain", 0, &farfield);
    equations_summary(eqns);

    Simulation *sim = simulation_create(eqns, argv[0]);
    simulation_set_max_time(sim, 100);
    simulation_set_out_time(sim, 1);
    simulation_summary(sim);

    double area = 1.47601797621980 * (1 + 0.562) / 2;
    double time = simulation_run(sim);
    analysis_polar(sim, "wing", &farfield, area, time);

    simulation_destroy(sim);
    equations_destroy(eqns);
    mesh_destroy(mesh);

    teal_deinit();
}
