#include <math.h>

#include "../test.h"
#include "euler.h"
#include "teal.h"
#include "utils.h"

static double test_consistency(const char *name, Vector velocity)
{
    double gamma = 1.4;
    Matrix basis = {
        .x = {.x = 0.6, .y = 0.8}, .y = {.x = -0.8, .y = 0.6}, .z = {.z = 1}};
    EulerPrimitive state = {.density = 1.4, .velocity = velocity, .pressure = 1};

    EulerConserved flux;
    Convective *convective = euler_convective(name);
    convective(&flux, &state, &state, &gamma, basis);

    double normal = vector_dot(velocity, basis.x);
    double mass = state.density * normal;
    Vector momentum = vector_add(vector_mul(mass, velocity), basis.x);
    double energy = normal * (3.5 + (0.7 * vector_norm2(velocity)));

    double error = fabs(flux.density - mass);
    error += vector_norm(vector_sub(flux.momentum, momentum));
    error += fabs(flux.energy - energy);
    return error;
}

int main(int argc, char **argv)
{
    teal_init(&argc, &argv);

    double gamma = 1.4;
    Matrix basis = {.x = {.x = 1}, .y = {.y = 1}, .z = {.z = 1}};
    EulerPrimitive left = {.density = 1.4, .velocity = {.x = 0.5}, .pressure = 1};
    EulerPrimitive right = {.density = 2.8, .pressure = 2};

    EulerConserved flux;
    Convective *convective = euler_convective("ausmdv");
    convective(&flux, &left, &right, &gamma, basis);
    test(is_close(flux.density, 0.0875));
    test(is_close(flux.momentum.x, 2.2375));

    const char *name[] = {"godunov", "roe",    "hll", "hllc",   "hlle",
                          "ausmd",   "ausmdv", "lxf", "central"};
    Vector velocity[] = {
        {0.3, 0.2, 0.1}, {-0.3, -0.2, 0.1}, {2, 1, 0.5}, {-2, -1, 0.5}};
    for (int i = 0; i < 9; i++) {
        for (int j = 0; j < 4; j++) {
            test(is_close(test_consistency(name[i], velocity[j]), 0));
        }
    }

    teal_deinit();
}
