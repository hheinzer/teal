#include <math.h>
#include <stdio.h>

#include "../test.h"
#include "euler.h"
#include "mesh.h"
#include "sync.h"
#include "teal.h"
#include "utils.h"

static void initial(void *primitive_, const double *property, Vector center,
                    double time, const void *context)
{
    EulerPrimitive *primitive = primitive_;
    primitive->density = 1.4 + (0.2 * sin(2 * M_PI * center.x));
    primitive->velocity.x = 1;
    primitive->velocity.y = 0;
    primitive->velocity.z = 0;
    primitive->pressure = 1;
}

static void run(const char *prefix, int num)
{
    Vector min_coord = {0, 0, 0};
    Vector max_coord = {1, 1, 1};
    Triple num_cells = {num, num, 0};
    Triple periodic = {1, 1, 0};
    Mesh *mesh = mesh_create(min_coord, max_coord, num_cells, periodic);
    mesh_generate(mesh);

    Equations *eqns = euler_create(mesh);
    equations_set_initial_condition(eqns, "domain", initial, 0);

    Simulation *sim = simulation_create(eqns, prefix);
    simulation_set_max_iter(sim, 1);
    simulation_run(sim);

    simulation_destroy(sim);
    equations_destroy(eqns);
    mesh_destroy(mesh);
}

static double test_read(const char *fname, int num)
{
    Vector min_coord = {0, 0, 0};
    Vector max_coord = {1, 1, 1};
    Triple num_cells = {num, num, 0};
    Triple periodic = {1, 1, 0};
    Mesh *mesh = mesh_create(min_coord, max_coord, num_cells, periodic);
    mesh_generate(mesh);

    Equations *eqns = euler_create(mesh);

    double time;
    equations_read(eqns, fname, &time);

    EulerPrimitive *primitive = eqns->primitive.data;

    double error = 0;
    for (int i = 0; i < mesh->cells.num_inner; i++) {
        EulerPrimitive exact;
        initial(&exact, 0, mesh->cells.center[i], 0, 0);
        error += fabs(primitive[i].density - exact.density);
    }
    sync_sum(&error, 1, MPI_DOUBLE);

    equations_destroy(eqns);
    mesh_destroy(mesh);
    return error;
}

int main(int argc, char **argv)
{
    teal_init(&argc, &argv);

    char first[256];
    char last[256];
    sprintf(first, "%s_00000.hdf", argv[0]);
    sprintf(last, "%s_00001.hdf", argv[0]);

    run(argv[0], 16);

    teal.restart = last;
    run(argv[0], 32);

    double error1 = test_read(first, 16);
    test(is_close(error1, 0));

    teal.restart = 0;
    teal.partitioned = 1;
    run(argv[0], 16);

    double error2 = test_read(first, 16);
    test(is_close(error2, 0));

    teal_deinit();
}
