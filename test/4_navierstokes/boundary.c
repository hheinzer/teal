#include <math.h>

#include "../test.h"
#include "mesh.h"
#include "navierstokes.h"
#include "sync.h"
#include "teal.h"
#include "utils.h"

static void modify(Vector *coord)
{
    coord->y += 0.2 * (1 - coord->y) * sin(M_PI * coord->x);
}

static void initial(void *primitive_, const double *property, Vector center,
                    double time, const void *context)
{
    NavierStokesPrimitive *primitive = primitive_;
    primitive->density = 1 + (0.2 * sin(3 * center.x) * cos(2 * center.y));
    primitive->velocity.x = 0.3 * sin(M_PI * center.x) * cos(center.y);
    primitive->velocity.y = 0.2 * sin(M_PI * center.y) * cos(center.x);
    primitive->velocity.z = 0;
    primitive->pressure = 1 + (0.1 * cos(center.x - center.y));
}

static double test_wall(int space_order)
{
    Vector min_coord = {0, 0, 0};
    Vector max_coord = {1, 1, 1};
    Triple num_cells = {32, 32, 0};
    Triple periodic = {0, 0, 0};
    Mesh *mesh = mesh_create(min_coord, max_coord, num_cells, periodic);
    mesh_modify(mesh, modify);
    mesh_generate(mesh);

    Equations *eqns = navierstokes_create(mesh);
    equations_set_property(eqns, "dynamic viscosity", 0.01);
    equations_set_space_order(eqns, space_order);
    equations_set_boundary_condition(eqns, "left", "wall", 0, 0);
    equations_set_boundary_condition(eqns, "right", "wall", 0, 0);
    equations_set_boundary_condition(eqns, "bottom", "wall", 0, 0);
    equations_set_boundary_condition(eqns, "top", "wall", 0, 0);
    equations_set_initial_condition(eqns, "domain", initial, 0);

    int num_inner = eqns->mesh->cells.num_inner;
    double *volume = eqns->mesh->cells.volume;

    NavierStokesPrimitive *primitive = eqns->primitive.data;
    NavierStokesConserved *derivative = teal_calloc(num_inner, sizeof(*derivative));

    equations_derivative(eqns, primitive, derivative, 0);

    double mass = 0;
    double energy = 0;
    for (int i = 0; i < num_inner; i++) {
        mass += volume[i] * derivative[i].density;
        energy += volume[i] * derivative[i].energy;
    }
    sync_sum(&mass, 1, MPI_DOUBLE);
    sync_sum(&energy, 1, MPI_DOUBLE);

    mesh_destroy(mesh);
    equations_destroy(eqns);

    teal_free(derivative);
    return fmax(fabs(mass), fabs(energy));
}

int main(int argc, char **argv)
{
    teal_init(&argc, &argv);

    double error1 = test_wall(1);
    double error2 = test_wall(2);
    test(is_close(error1, 0));
    test(is_close(error2, 0));

    teal_deinit();
}
