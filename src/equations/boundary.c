#include <assert.h>

#include "equations.h"
#include "face.h"

void equations_boundary(const Equations *eqns, void *primitive_, double time)
{
    assert(eqns && primitive_);

    Vector *center = eqns->mesh->cells.center;

    Pair *cell_idx = eqns->mesh->faces.cell_idx;
    Matrix *basis = eqns->mesh->faces.basis;

    int num_inner = eqns->mesh->entities.num_inner;
    int *face_off = &eqns->mesh->entities.face_off[num_inner];

    int stride = eqns->primitive.stride;
    double (*primitive)[stride] = primitive_;
    double *property = eqns->properties.data;

    int num = eqns->boundary.num;
    Compute **compute = eqns->boundary.compute;
    Boundary **condition = eqns->boundary.condition;
    const void **context = eqns->boundary.context;

    for (int i = 0; i < num; i++) {
        if (compute[i]) {
            for (int j = face_off[i]; j < face_off[i + 1]; j++) {
                int left = cell_idx[j].left;
                int right = cell_idx[j].right;
                compute[i](primitive[right], property, center[right], time,
                           primitive[left]);
            }
        }
        else {
            assert(condition[i]);
            for (int j = face_off[i]; j < face_off[i + 1]; j++) {
                int left = cell_idx[j].left;
                int right = cell_idx[j].right;
                condition[i](primitive[right], primitive[left], property, basis[j],
                             context[i]);
            }
        }
    }
}

void equations_boundary_face(const Equations *eqns, void *primitive_,
                             const void *gradient_, double time)
{
    assert(eqns && primitive_ && gradient_);

    Vector *center = eqns->mesh->faces.center;
    VectorPair *offset = eqns->mesh->faces.offset;

    Pair *cell_idx = eqns->mesh->faces.cell_idx;
    Matrix *basis = eqns->mesh->faces.basis;

    int num_inner = eqns->mesh->entities.num_inner;
    int *face_off = &eqns->mesh->entities.face_off[num_inner];

    int stride = eqns->primitive.stride;
    double (*primitive)[stride] = primitive_;
    const Vector(*gradient)[stride] = gradient_;
    double *property = eqns->properties.data;

    int num = eqns->boundary.num;
    Compute **compute = eqns->boundary.compute;
    Boundary **condition = eqns->boundary.condition;
    const void **context = eqns->boundary.context;

    double primitive_l[stride];

    for (int i = 0; i < num; i++) {
        if (compute[i]) {
            for (int j = face_off[i]; j < face_off[i + 1]; j++) {
                int left = cell_idx[j].left;
                int right = cell_idx[j].right;
                face_reconstruct(primitive_l, primitive[left], gradient[left],
                                 offset[j].left, stride);
                compute[i](primitive[right], property, center[j], time, primitive_l);
            }
        }
        else {
            assert(condition[i]);
            for (int j = face_off[i]; j < face_off[i + 1]; j++) {
                int left = cell_idx[j].left;
                int right = cell_idx[j].right;
                face_reconstruct(primitive_l, primitive[left], gradient[left],
                                 offset[j].left, stride);
                condition[i](primitive[right], primitive_l, property, basis[j],
                             context[i]);
            }
        }
    }
}
