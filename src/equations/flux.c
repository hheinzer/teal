#include <assert.h>
#include <string.h>

#include "equations.h"
#include "face.h"
#include "limiter.h"
#include "teal.h"

static int entity_index(const Mesh *mesh, const char *entity)
{
    for (int i = mesh->entities.num_inner; i < mesh->entities.off_boundary; i++) {
        if (!strcmp(mesh->entities.name[i], entity)) {
            return i;
        }
    }
    teal_error("invalid entity (%s)", entity);
}

static void initialize_flux(const Equations *eqns, void *flux_, int index)
{
    int *face_off = eqns->mesh->entities.face_off;

    int stride = eqns->conserved.stride;
    double (*flux)[stride] = flux_;

    for (int i = face_off[index], j = 0; i < face_off[index + 1]; i++, j++) {
        for (int k = 0; k < stride; k++) {
            flux[j][k] = 0;
        }
    }
}

static void compute_convective_flux_O1(const Equations *eqns, const void *primitive_, void *flux_,
                                       int index)
{
    Pair *cell_idx = eqns->mesh->faces.cell_idx;
    Matrix *basis = eqns->mesh->faces.basis;

    int *face_off = eqns->mesh->entities.face_off;

    int stride_p = eqns->primitive.stride;
    int stride_c = eqns->conserved.stride;
    const double (*primitive)[stride_p] = primitive_;
    double (*flux)[stride_c] = flux_;
    double *property = eqns->properties.data;

    Convective *convective = eqns->convective.flux;
    double flux_f[stride_c];

    for (int i = face_off[index], j = 0; i < face_off[index + 1]; i++, j++) {
        int left = cell_idx[i].left;
        int right = cell_idx[i].right;
        convective(flux_f, primitive[left], primitive[right], property, basis[i]);
        for (int k = 0; k < stride_c; k++) {
            flux[j][k] += flux_f[k];
        }
    }
}

static void compute_viscous_flux_O2(const Equations *eqns, const void *primitive_, void *flux_,
                                    const void *gradient_, int index)
{
    Pair *cell_idx = eqns->mesh->faces.cell_idx;
    Matrix *basis = eqns->mesh->faces.basis;
    VectorNorm *correction = eqns->mesh->faces.correction;

    int *face_off = eqns->mesh->entities.face_off;

    int stride_p = eqns->primitive.stride;
    int stride_c = eqns->conserved.stride;
    const double (*primitive)[stride_p] = primitive_;
    double (*flux)[stride_c] = flux_;
    const Vector(*gradient)[stride_p] = gradient_;
    double *property = eqns->properties.data;

    Viscous *viscous = eqns->viscous.flux;
    double primitive_m[stride_p];
    Vector gradient_m[stride_p];
    double flux_f[stride_c];

    for (int i = face_off[index], j = 0; i < face_off[index + 1]; i++, j++) {
        int left = cell_idx[i].left;
        int right = cell_idx[i].right;
        face_average(primitive_m, primitive[left], primitive[right], stride_p);
        memcpy(gradient_m, gradient[left], sizeof(gradient_m));
        face_correct(gradient_m, primitive[left], primitive[right], correction[i], stride_p);
        viscous(flux_f, primitive_m, gradient_m, property, basis[i]);
        for (int k = 0; k < stride_c; k++) {
            flux[j][k] -= flux_f[k];
        }
    }
}

static void compute_convective_flux_O2(const Equations *eqns, const void *primitive_, void *flux_,
                                       const void *gradient_, int index)
{
    Pair *cell_idx = eqns->mesh->faces.cell_idx;
    Matrix *basis = eqns->mesh->faces.basis;
    VectorPair *offset = eqns->mesh->faces.offset;

    int *face_off = eqns->mesh->entities.face_off;

    int stride_p = eqns->primitive.stride;
    int stride_c = eqns->conserved.stride;
    const double (*primitive)[stride_p] = primitive_;
    double (*flux)[stride_c] = flux_;
    const Vector(*gradient)[stride_p] = gradient_;
    double *property = eqns->properties.data;

    Convective *convective = eqns->convective.flux;
    double primitive_l[stride_p];
    double flux_f[stride_c];

    for (int i = face_off[index], j = 0; i < face_off[index + 1]; i++, j++) {
        int left = cell_idx[i].left;
        int right = cell_idx[i].right;
        face_reconstruct(primitive_l, primitive[left], gradient[left], offset[i].left, stride_p);
        convective(flux_f, primitive_l, primitive[right], property, basis[i]);
        for (int k = 0; k < stride_c; k++) {
            flux[j][k] += flux_f[k];
        }
    }
}

void equations_flux(const Equations *eqns, const char *entity, void *primitive, void *flux,
                    double time)
{
    assert(eqns && entity && primitive);

    int index = entity_index(eqns->mesh, entity);

    initialize_flux(eqns, flux, index);

    equations_boundary(eqns, primitive, time);

    switch (eqns->space_order) {
        case 1: {
            if (eqns->convective.flux) {
                compute_convective_flux_O1(eqns, primitive, flux, index);
            }
            break;
        }
        case 2: {
            int num_cells = eqns->mesh->cells.num;
            int stride = eqns->primitive.stride;

            Vector(*gradient)[stride] = teal_calloc(num_cells, sizeof(*gradient));
            equations_gradient(eqns, primitive, gradient);

            if (eqns->viscous.flux) {
                compute_viscous_flux_O2(eqns, primitive, flux, gradient, index);
            }

            if (eqns->limiter.kind != NONE) {
                equations_limiter(eqns, primitive, gradient);
            }

            if (eqns->convective.flux) {
                equations_boundary_face(eqns, primitive, gradient, time);
                compute_convective_flux_O2(eqns, primitive, flux, gradient, index);
            }

            teal_free(gradient);
            break;
        }
        default: teal_error("invalid space order (%d)", eqns->space_order);
    }
}
