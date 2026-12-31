#include <math.h>
#include <stdio.h>
#include <string.h>

#include "navierstokes.h"
#include "sync.h"

static const double mach = 0.3, reynolds = 1000;

static void monitor(const Simulation *sim, double time)
{
    const Equations *eqns = sim->eqns;
    const Mesh *mesh = eqns->mesh;

    int idx = 0;
    while (strcmp(mesh->entities.name[idx], "wall") != 0) {
        idx += 1;
    }
    int off = mesh->entities.face_off[idx];
    int num = mesh->entities.face_off[idx + 1] - off;

    NavierStokesConserved *convective = teal_calloc(num, sizeof(*convective));
    NavierStokesConserved *viscous = teal_calloc(num, sizeof(*viscous));
    equations_flux(eqns, "wall", eqns->primitive.data, convective, viscous, time);

    double pressure = 0, friction = 0;
    for (int i = 0; i < num; i++) {
        double area = mesh->faces.area[off + i];
        pressure += convective[i].momentum.x * area;
        friction -= viscous[i].momentum.x * area;
    }
    sync_sum(&pressure, 1, MPI_DOUBLE);
    sync_sum(&friction, 1, MPI_DOUBLE);

    if (sync.rank == 0) {
        char fname[256];
        sprintf(fname, "%s_drag.dat", sim->prefix);
        FILE *file = fopen(fname, (time > 0) ? "a" : "w");
        if (!file) {
            teal_error("could not open file (%s)", fname);
        }
        double factor = 8 / M_PI;
        fprintf(file, "%g %g %g\n", time, factor * pressure, factor * friction);
        fclose(file);
    }

    teal_free(viscous);
    teal_free(convective);
}

int main(int argc, char **argv)
{
    teal_init(&argc, &argv);

    Mesh *mesh = mesh_read("run/sphere/mesh.msh");
    mesh_generate(mesh);
    mesh_summary(mesh);

    NavierStokesPrimitive farfield = {
        .density = 1, .velocity = {.x = 1}, .pressure = 1 / (1.4 * sq(mach))};

    Equations *eqns = navierstokes_create(mesh);
    equations_set_boundary_condition(eqns, "wall", "wall", 0, 0);
    equations_set_boundary_condition(eqns, "farfield", "farfield", 0, &farfield);
    equations_set_initial_condition(eqns, "domain", 0, &farfield);
    equations_set_property(eqns, "dynamic viscosity", 1 / reynolds);
    equations_summary(eqns);

    Simulation *sim = simulation_create(eqns, argv[0]);
    simulation_set_max_time(sim, 100);
    simulation_set_out_time(sim, 0.1);
    simulation_set_monitor(sim, monitor, 100);
    simulation_summary(sim);

    simulation_run(sim);

    simulation_destroy(sim);
    equations_destroy(eqns);
    mesh_destroy(mesh);

    teal_deinit();
}
