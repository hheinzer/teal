#include <assert.h>
#include <math.h>

#include "euler.h"
#include "floor.h"

double euler_timestep(const void *primitive_, const double *property, double volume,
                      Vector projection)
{
    const EulerPrimitive *primitive = primitive_;
    double gamma = property[EULER_HEAT_CAPACITY_RATIO];

    double speed_of_sound = sqrt(gamma * primitive->pressure / primitive->density);

    double lambda_c_x = (fabs(primitive->velocity.x) + speed_of_sound) * projection.x;
    double lambda_c_y = (fabs(primitive->velocity.y) + speed_of_sound) * projection.y;
    double lambda_c_z = (fabs(primitive->velocity.z) + speed_of_sound) * projection.z;

    return volume / (lambda_c_x + lambda_c_y + lambda_c_z);
}

void euler_primitive(void *primitive_, const void *conserved_, const double *property)
{
    EulerPrimitive *primitive = primitive_;
    const EulerConserved *conserved = conserved_;
    double gamma = property[EULER_HEAT_CAPACITY_RATIO];

    double density = conserved->density;
    primitive->density = (density < state_floor) ? state_floor : density;
    primitive->velocity = vector_div(conserved->momentum, primitive->density);

    double pressure =
        (gamma - 1) * (conserved->energy -
                       (vector_dot(conserved->momentum, primitive->velocity) / 2));
    primitive->pressure = (pressure < state_floor) ? state_floor : pressure;
}

void euler_conserved(void *conserved_, const void *primitive_, const double *property)
{
    EulerConserved *conserved = conserved_;
    const EulerPrimitive *primitive = primitive_;
    double gamma = property[EULER_HEAT_CAPACITY_RATIO];

    conserved->density = primitive->density;
    conserved->momentum = vector_mul(conserved->density, primitive->velocity);
    conserved->energy = (primitive->pressure / (gamma - 1)) +
                        (vector_dot(conserved->momentum, primitive->velocity) / 2);
}

Equations *euler_create(const Mesh *mesh)
{
    assert(mesh);

    Equations *eqns = equations_create(mesh, "euler", euler_timestep, euler_convective,
                                       0, euler_boundary);

    const char *primitive[] = {"density", "velocity", "pressure"};
    equations_create_primitive(eqns, primitive, (int[]){1, 3, 1}, euler_primitive, 3);

    const char *conserved[] = {"density", "momentum", "energy"};
    equations_create_conserved(eqns, conserved, (int[]){1, 3, 1}, euler_conserved, 3);

    const char *property[] = {"heat capacity ratio"};
    equations_create_properties(eqns, property, (double[]){1.4}, 1);

    equations_set_space_order(eqns, 2);
    equations_set_convective_flux(eqns, "hllc");
    equations_set_limiter(eqns, "barth jespersen", 0);

    return eqns;
}
