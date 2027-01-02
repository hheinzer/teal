#include <math.h>
#include <stdio.h>

#include "euler.h"

static const double radius = 1, max_angle = 75 * M_PI / 180;

static void bend(Vector *coord)
{
    double r = coord->x;
    double angle = coord->y;
    coord->x = -r * cos(angle);
    coord->y = -r * sin(angle);
}

int main(int argc, char **argv)
{
    teal_init(&argc, &argv);

    const char *flux = (argc > 1) ? argv[1] : "hlle";

    Vector min_coord = {.x = radius, .y = -max_angle};
    Vector max_coord = {.x = 2.2 * radius, .y = max_angle};
    Triple num_cells = {.x = 60, .y = 320};
    Mesh *mesh = mesh_create(min_coord, max_coord, num_cells, (Triple){0});
    mesh_modify(mesh, bend);
    mesh_generate(mesh);
    mesh_summary(mesh);

    EulerPrimitive inlet = {.density = 1.4, .velocity = {.x = 10}, .pressure = 1};

    Equations *eqns = euler_create(mesh);
    equations_set_space_order(eqns, 1);
    equations_set_convective_flux(eqns, flux);
    equations_set_boundary_condition(eqns, "left", "slipwall", 0, 0);
    equations_set_boundary_condition(eqns, "right", "supersonic inflow", 0, &inlet);
    equations_set_boundary_condition(eqns, "bottom", "supersonic outflow", 0, 0);
    equations_set_boundary_condition(eqns, "top", "supersonic outflow", 0, 0);
    equations_set_initial_condition(eqns, "domain", 0, &inlet);
    equations_summary(eqns);

    String prefix;
    sprintf(prefix, "%s_%s", argv[0], flux);

    Simulation *sim = simulation_create(eqns, prefix);
    simulation_set_max_time(sim, 5);
    simulation_set_out_time(sim, 1);
    simulation_summary(sim);

    simulation_run(sim);

    simulation_destroy(sim);
    equations_destroy(eqns);
    mesh_destroy(mesh);

    teal_deinit();
}
