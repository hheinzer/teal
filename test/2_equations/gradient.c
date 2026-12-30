#include <math.h>
#include <string.h>

#include "../test.h"
#include "equations.h"
#include "mesh.h"
#include "sync.h"
#include "teal.h"
#include "utils.h"

static double timestep(const void *primitive, const double *property, double volume,
                       Vector projection)
{
    return 1;
}

static void compute(void *primitive_, const double *property, Vector center,
                    double time, const void *context)
{
    double fac = 2 * M_PI;
    Vector *velocity = primitive_;
    velocity->x = sin(fac * center.x) * cos(fac * center.y) * cos(fac * center.z);
    velocity->y = cos(fac * center.x) * sin(fac * center.y) * cos(fac * center.z);
    velocity->z = 0;
}

static double test_gradient(int num)
{
    Vector min_coord = {0, 0, 0};
    Vector max_coord = {1, 1, 1};
    Triple num_cells = {num, num, num};
    Triple periodic = {1, 1, 1};
    Mesh *mesh = mesh_create(min_coord, max_coord, num_cells, periodic);
    mesh_generate(mesh);

    Equations *eqns = equations_create(mesh, "test", timestep, 0, 0, 0);
    equations_create_primitive(eqns, (const char *[]){"velocity"}, (int[]){3}, 0, 1);
    equations_set_initial_condition(eqns, "domain", compute, 0);

    int num_inner = eqns->mesh->cells.num_inner;
    int num_cells_ = eqns->mesh->cells.num;
    double *volume = eqns->mesh->cells.volume;
    double sum_volume = eqns->mesh->cells.sum_volume;
    Vector *center = eqns->mesh->cells.center;

    int stride = eqns->primitive.stride;
    double (*primitive)[stride] = eqns->primitive.data;
    Vector(*gradient)[stride] = teal_calloc(num_cells_, (int)sizeof(*gradient));

    equations_gradient(eqns, primitive, gradient);

    double error[stride];
    memset(error, 0, sizeof(error));

    double fac = 2 * M_PI;
    for (int i = 0; i < num_inner; i++) {
        double x = center[i].x, y = center[i].y, z = center[i].z;

        Vector exact[stride];
        exact[0].x = fac * cos(fac * x) * cos(fac * y) * cos(fac * z);
        exact[0].y = -fac * sin(fac * x) * sin(fac * y) * cos(fac * z);
        exact[0].z = -fac * sin(fac * x) * cos(fac * y) * sin(fac * z);
        exact[1].x = -fac * sin(fac * x) * sin(fac * y) * cos(fac * z);
        exact[1].y = fac * cos(fac * x) * cos(fac * y) * cos(fac * z);
        exact[1].z = -fac * cos(fac * x) * sin(fac * y) * sin(fac * z);
        exact[2] = (Vector){0, 0, 0};

        for (int j = 0; j < stride; j++) {
            error[j] += volume[i] * vector_norm2(vector_sub(gradient[i][j], exact[j]));
        }
    }

    sync_sum(error, stride, MPI_DOUBLE);

    double max_error = 0;
    for (int i = 0; i < stride; i++) {
        error[i] = sqrt(error[i] / sum_volume);
        if (error[i] > max_error) {
            max_error = error[i];
        }
    }

    mesh_destroy(mesh);
    equations_destroy(eqns);

    teal_free(gradient);
    return max_error;
}

static void modify(Vector *coord)
{
    coord->x += (0.5 * coord->y) + (0.25 * coord->z);
    coord->y += 0.5 * coord->z;
}

static double test_linear(Triple num_cells, Vector exact)
{
    Vector min_coord = {0, 0, 0};
    Vector max_coord = {1, 1, 1};
    Triple periodic = {0, 0, 0};
    Mesh *mesh = mesh_create(min_coord, max_coord, num_cells, periodic);
    mesh_modify(mesh, modify);
    mesh_generate(mesh);

    Equations *eqns = equations_create(mesh, "test", timestep, 0, 0, 0);
    equations_create_primitive(eqns, (const char *[]){"scalar"}, (int[]){1}, 0, 1);

    int num_inner = eqns->mesh->cells.num_inner;
    int num_cells_ = eqns->mesh->cells.num;
    Vector *center = eqns->mesh->cells.center;

    double *primitive = eqns->primitive.data;
    Vector *gradient = teal_calloc(num_cells_, sizeof(*gradient));

    for (int i = 0; i < num_cells_; i++) {
        primitive[i] = vector_dot(exact, center[i]);
    }

    equations_gradient(eqns, primitive, gradient);

    double error = 0;
    for (int i = 0; i < num_inner; i++) {
        error += vector_norm(vector_sub(gradient[i], exact));
    }
    sync_sum(&error, 1, MPI_DOUBLE);

    mesh_destroy(mesh);
    equations_destroy(eqns);

    teal_free(gradient);
    return error;
}

int main(int argc, char **argv)
{
    teal_init(&argc, &argv);

    double error16 = test_gradient(16);
    double error32 = test_gradient(32);
    double error64 = test_gradient(64);

    double rate1 = log(error16 / error32) / log(2);
    double rate2 = log(error32 / error64) / log(2);
    test(rate1 > 1.99);
    test(rate2 > 1.99);

    double error1 = test_linear((Triple){16, 1, 1}, (Vector){1, 0, 0});
    double error2 = test_linear((Triple){16, 16, 1}, (Vector){1, 2, 0});
    double error3 = test_linear((Triple){16, 16, 16}, (Vector){1, 2, 3});
    test(is_close(error1, 0));
    test(is_close(error2, 0));
    test(is_close(error3, 0));

    teal_deinit();
}
