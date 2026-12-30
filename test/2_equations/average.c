#include "../test.h"
#include "equations.h"
#include "mesh.h"
#include "teal.h"
#include "utils.h"

static double timestep(const void *primitive, const double *property, double volume,
                       Vector projection)
{
    return 1;
}

static void initial(void *primitive_, const double *property, Vector center,
                    double time, const void *context)
{
    Vector *velocity = primitive_;
    velocity->x = center.x;
    velocity->y = center.y;
    velocity->z = 1;
}

int main(int argc, char **argv)
{
    teal_init(&argc, &argv);

    Vector min_coord = {0, 0, 0};
    Vector max_coord = {1, 1, 1};
    Triple num_cells = {16, 16, 16};
    Triple periodic = {1, 1, 1};
    Mesh *mesh = mesh_create(min_coord, max_coord, num_cells, periodic);

    Vector root = {.x = 0.25};
    Vector normal = {.x = 1};
    mesh_split(mesh, "domain", root, normal);
    mesh_generate(mesh);

    Equations *eqns = equations_create(mesh, "test", timestep, 0, 0, 0);
    equations_create_primitive(eqns, (const char *[]){"velocity"}, (int[]){3}, 0, 1);
    equations_set_initial_condition(eqns, "domain-a", initial, 0);
    equations_set_initial_condition(eqns, "domain-b", initial, 0);

    Vector average_a;
    equations_average(eqns, "domain-a", eqns->primitive.data, &average_a);
    test(is_close(average_a.x, 0.125));
    test(is_close(average_a.y, 0.5));
    test(is_close(average_a.z, 1));

    Vector average_b;
    equations_average(eqns, "domain-b", eqns->primitive.data, &average_b);
    test(is_close(average_b.x, 0.625));
    test(is_close(average_b.y, 0.5));
    test(is_close(average_b.z, 1));

    mesh_destroy(mesh);
    equations_destroy(eqns);

    teal_deinit();
}
