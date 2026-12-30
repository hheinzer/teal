#include <math.h>

#include "../test.h"
#include "euler.h"
#include "teal.h"
#include "utils.h"

int main(int argc, char **argv)
{
    teal_init(&argc, &argv);

    double gamma = 1.4;
    EulerPrimitive primitive;

    EulerConserved regular = {.density = 2, .momentum = {.x = 2}, .energy = 3.5};
    euler_primitive(&primitive, &regular, &gamma);
    test(is_close(primitive.density, 2));
    test(is_close(primitive.velocity.x, 1));
    test(is_close(primitive.pressure, 1));

    EulerConserved negative_pressure = {
        .density = 1, .momentum = {.x = 1}, .energy = 0.4};
    euler_primitive(&primitive, &negative_pressure, &gamma);
    test(primitive.pressure > 0);

    EulerConserved nan_density = {.density = NAN, .energy = 1};
    euler_primitive(&primitive, &nan_density, &gamma);
    test(isnan(primitive.density));

    EulerConserved nan_energy = {.density = 1, .energy = NAN};
    euler_primitive(&primitive, &nan_energy, &gamma);
    test(isnan(primitive.pressure));

    EulerPrimitive left = {.density = 1, .velocity = {.x = -1e-5}, .pressure = 1e-8};
    EulerPrimitive right = {.density = 1, .velocity = {.x = 1e-5}, .pressure = 1e-8};
    EulerPrimitive middle = euler_riemann(left, right, gamma, 0);
    test(middle.pressure > 0 && middle.pressure < left.pressure);

    teal_deinit();
}
