#include "local.h"

Euler global_to_local(const EulerPrimitive *global, const double *property,
                      Matrix basis)
{
    Euler local;
    local.density = global->density;
    local.velocity = matrix_vector(basis, global->velocity);
    local.pressure = global->pressure;
    local.momentum = vector_mul(local.density, local.velocity);
    local.energy = (local.pressure / (property[EULER_HEAT_CAPACITY_RATIO] - 1)) +
                   (vector_dot(local.momentum, local.velocity) / 2);
    return local;
}
