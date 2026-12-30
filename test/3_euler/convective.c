#include "../test.h"
#include "euler.h"
#include "teal.h"
#include "utils.h"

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

    teal_deinit();
}
