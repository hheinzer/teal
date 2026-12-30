#include <math.h>
#include <string.h>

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
    primitive->velocity.x = 0.3 * cos(center.x) * cos(center.y);
    primitive->velocity.y = 0.2 * sin(center.y) * cos(center.x);
    primitive->velocity.z = 0;
    primitive->pressure = 1 + (0.1 * cos(center.x - center.y));
}

static double test_flux(int space_order)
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
    equations_set_boundary_condition(eqns, "left", "custom", initial, 0);
    equations_set_boundary_condition(eqns, "right", "supersonic outflow", 0, 0);
    equations_set_boundary_condition(eqns, "bottom", "wall", 0, 0);
    equations_set_boundary_condition(eqns, "top", "slipwall", 0, 0);
    equations_set_initial_condition(eqns, "domain", initial, 0);

    int num_inner = eqns->mesh->cells.num_inner;
    double *volume = eqns->mesh->cells.volume;
    double *area = eqns->mesh->faces.area;
    int *face_off = eqns->mesh->entities.face_off;

    int stride = eqns->conserved.stride;
    double (*derivative)[stride] = teal_calloc(num_inner, sizeof(*derivative));
    equations_derivative(eqns, eqns->primitive.data, derivative, 0);

    double sum[stride];
    memset(sum, 0, sizeof(sum));

    for (int i = 0; i < num_inner; i++) {
        for (int j = 0; j < stride; j++) {
            sum[j] += volume[i] * derivative[i][j];
        }
    }

    for (int i = eqns->mesh->entities.num_inner; i < eqns->mesh->entities.off_boundary;
         i++) {
        int num_faces = face_off[i + 1] - face_off[i];
        double (*convective)[stride] = teal_calloc(num_faces, sizeof(*convective));
        double (*viscous)[stride] = teal_calloc(num_faces, sizeof(*viscous));
        equations_flux(eqns, eqns->mesh->entities.name[i], eqns->primitive.data,
                       convective, viscous, 0);
        for (int j = face_off[i], k = 0; j < face_off[i + 1]; j++, k++) {
            for (int l = 0; l < stride; l++) {
                sum[l] += area[j] * (convective[k][l] - viscous[k][l]);
            }
        }
        teal_free(convective);
        teal_free(viscous);
    }
    sync_sum(sum, stride, MPI_DOUBLE);

    double error = 0;
    for (int i = 0; i < stride; i++) {
        error += fabs(sum[i]);
    }

    mesh_destroy(mesh);
    equations_destroy(eqns);

    teal_free(derivative);
    return error;
}

int main(int argc, char **argv)
{
    teal_init(&argc, &argv);

    double error1 = test_flux(1);
    double error2 = test_flux(2);
    test(is_close(error1, 0));
    test(is_close(error2, 0));

    teal_deinit();
}
