#include <math.h>

#include "../test.h"
#include "euler.h"
#include "mesh.h"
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
    EulerPrimitive *primitive = primitive_;
    primitive->density = 1 + (0.2 * sin(3 * center.x) * cos(2 * center.y));
    primitive->velocity.x = 0.3 * sin(M_PI * center.x) * cos(center.y);
    primitive->velocity.y = 0.2 * sin(M_PI * center.y) * cos(center.x);
    primitive->velocity.z = 0;
    primitive->pressure = 1 + (0.1 * cos(center.x - center.y));
}

static double test_slipwall(int space_order)
{
    Vector min_coord = {0, 0, 0};
    Vector max_coord = {1, 1, 1};
    Triple num_cells = {32, 32, 0};
    Triple periodic = {0, 0, 0};
    Mesh *mesh = mesh_create(min_coord, max_coord, num_cells, periodic);
    mesh_modify(mesh, modify);
    mesh_generate(mesh);

    Equations *eqns = euler_create(mesh);
    equations_set_space_order(eqns, space_order);
    equations_set_boundary_condition(eqns, "left", "slipwall", 0, 0);
    equations_set_boundary_condition(eqns, "right", "slipwall", 0, 0);
    equations_set_boundary_condition(eqns, "bottom", "slipwall", 0, 0);
    equations_set_boundary_condition(eqns, "top", "slipwall", 0, 0);
    equations_set_initial_condition(eqns, "domain", initial, 0);

    int num_inner = eqns->mesh->cells.num_inner;
    double *volume = eqns->mesh->cells.volume;

    EulerPrimitive *primitive = eqns->primitive.data;
    EulerConserved *derivative = teal_calloc(num_inner, sizeof(*derivative));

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

static double test_subsonic_outflow(void)
{
    double gamma = 1.4;
    Matrix basis = {.x = {.x = 0.6, .y = 0.8}};
    EulerPrimitive inner = {.density = 1.4, .velocity = {.x = 0.5}, .pressure = 1};
    EulerPrimitive outlet = {.pressure = 0.9};

    EulerPrimitive outer;
    Boundary *boundary = euler_boundary("subsonic outflow");
    boundary(&outer, &inner, &gamma, basis, &outlet);

    double velocity = vector_dot(vector_sub(outer.velocity, inner.velocity), basis.x);
    return velocity + ((outer.pressure - inner.pressure) / inner.density);
}

int main(int argc, char **argv)
{
    teal_init(&argc, &argv);

    double error1 = test_slipwall(1);
    double error2 = test_slipwall(2);
    double error3 = test_subsonic_outflow();
    test(is_close(error1, 0));
    test(is_close(error2, 0));
    test(is_close(error3, 0));

    teal_deinit();
}
