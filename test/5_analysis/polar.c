#include <math.h>
#include <stdio.h>

#include "../test.h"
#include "analysis.h"
#include "euler.h"
#include "h5io.h"
#include "mesh.h"
#include "sync.h"
#include "teal.h"
#include "utils.h"

static void modify(Vector *coord)
{
    double radius = 1 + coord->y;
    double angle = (1 - coord->x) * M_PI / 2;
    coord->x = radius * cos(angle);
    coord->y = radius * sin(angle);
}

static void vortex(void *primitive_, const double *property, Vector center, double time,
                   const void *context)
{
    EulerPrimitive *primitive = primitive_;
    double radius2 = sq(center.x) + sq(center.y);
    primitive->density = 1;
    primitive->velocity.x = center.y / radius2;
    primitive->velocity.y = -center.x / radius2;
    primitive->velocity.z = 0;
    primitive->pressure = 2 - (1 / (2 * radius2));
}

static double test_polar(const char *prefix, int num)
{
    Vector min_coord = {0, 0, 0};
    Vector max_coord = {1, 1, 1};
    Triple num_cells = {num, num, 0};
    Triple periodic = {0, 0, 0};
    Mesh *mesh = mesh_create(min_coord, max_coord, num_cells, periodic);
    mesh_modify(mesh, modify);
    mesh_generate(mesh);

    Equations *eqns = euler_create(mesh);
    equations_set_limiter(eqns, "venkatakrishnan", 1);
    equations_set_boundary_condition(eqns, "left", "custom", vortex, 0);
    equations_set_boundary_condition(eqns, "right", "custom", vortex, 0);
    equations_set_boundary_condition(eqns, "bottom", "slipwall", 0, 0);
    equations_set_boundary_condition(eqns, "top", "slipwall", 0, 0);
    equations_set_initial_condition(eqns, "domain", vortex, 0);

    Simulation *sim = simulation_create(eqns, prefix);
    simulation_set_termination(sim, "maximum", 1e-5);
    simulation_set_advance(sim, "implicit euler", 100, 0);

    EulerPrimitive reference = {.density = 2, .velocity = {.x = 1}, .pressure = 1};
    double time = simulation_run(sim);
    analysis_polar(sim, "bottom", &reference, 1, time);

    char fname[256];
    sprintf(fname, "%s_polar_0.h5", prefix);

    int root = (sync.rank == 0);
    double lift_c;
    double drag_c;
    hid_t file = h5io_file_open(fname);
    h5io_dataset_read("lift_c", &lift_c, root, 1, H5T_NATIVE_DOUBLE, file);
    h5io_dataset_read("drag_c", &drag_c, root, 1, H5T_NATIVE_DOUBLE, file);
    h5io_file_close(file);

    double error = root ? fmax(fabs(lift_c + 0.5), fabs(drag_c + 0.5)) : 0;
    sync_max(&error, 1, MPI_DOUBLE);

    simulation_destroy(sim);
    equations_destroy(eqns);
    mesh_destroy(mesh);
    return error;
}

int main(int argc, char **argv)
{
    teal_init(&argc, &argv);

    double error16 = test_polar(argv[0], 16);
    double error32 = test_polar(argv[0], 32);

    double rate = log(error16 / error32) / log(2);
    test(rate > 1.8);

    teal_deinit();
}
