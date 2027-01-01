#include <math.h>

#include "euler.h"
#include "floor.h"
#include "teal.h"

static const double pvrs_threshold = 2;
static const double rel_tol = 1e-6;
static const int max_newton = 20;

static double guess_pressure(EulerPrimitive left, EulerPrimitive right, double c_l,
                             double c_r, const double *g)
{
    double cup = (left.density + right.density) * (c_l + c_r) / 4;
    double diff = left.velocity.x - right.velocity.x;
    double pvrs =
        fmax((left.pressure + right.pressure) + (diff * cup), state_floor) / 2;
    double pmin = fmin(left.pressure, right.pressure);
    double pmax = fmax(left.pressure, right.pressure);
    double qmax = pmax / pmin;

    if (qmax <= pvrs_threshold && pmin <= pvrs && pvrs <= pmax) {
        return pvrs;  // primitive variable estimate (pressures are comparable)
    }

    if (pvrs < pmin) {  // two-rarefaction estimate (pressure drops on both sides)
        double ratio = pow(left.pressure / right.pressure, g[1]);
        double guess = ((ratio * left.velocity.x / c_l) + (right.velocity.x / c_r) +
                        (g[4] * (ratio - 1))) /
                       ((ratio / c_l) + (1 / c_r));
        double theta_l = 1 + (g[7] * (left.velocity.x - guess) / c_l);
        double theta_r = 1 + (g[7] * (guess - right.velocity.x) / c_r);
        return ((left.pressure * pow(theta_l, g[3])) +
                (right.pressure * pow(theta_r, g[3]))) /
               2;
    }

    // two-shock estimate (all other cases)
    double scale_l = sqrt((g[5] / left.density) / ((g[6] * left.pressure) + pvrs));
    double scale_r = sqrt((g[5] / right.density) / ((g[6] * right.pressure) + pvrs));
    return ((scale_l * left.pressure) + (scale_r * right.pressure) + diff) /
           (scale_l + scale_r);
}

static void prefun(double *f, double *df, double pold, EulerPrimitive state, double c,
                   const double *g)
{
    if (pold <= state.pressure) {  // rarefaction
        double ratio = pold / state.pressure;
        *f = g[4] * c * (pow(ratio, g[1]) - 1);
        *df = (1 / (state.density * c)) * pow(ratio, -g[2]);
    }
    else {  // shock
        double a = g[5] / state.density;
        double b = g[6] * state.pressure;
        double root = sqrt(a / (b + pold));
        *f = (pold - state.pressure) * root;
        *df = (1 - ((pold - state.pressure) / (b + pold) / 2)) * root;
    }
}

static void solve(double *u_star, double *p_star, EulerPrimitive left,
                  EulerPrimitive right, double c_l, double c_r, const double *g)
{
    double diff = right.velocity.x - left.velocity.x;
    double pold = guess_pressure(left, right, c_l, c_r, g);
    for (int iter = 0; iter < max_newton; iter++) {
        double f_l;
        double df_l;
        prefun(&f_l, &df_l, pold, left, c_l, g);

        double f_r;
        double df_r;
        prefun(&f_r, &df_r, pold, right, c_r, g);

        double pnew = pold - ((f_l + f_r + diff) / (df_l + df_r));
        if (2 * fabs((pnew - pold) / (pnew + pold)) <= rel_tol) {
            *u_star = (left.velocity.x + right.velocity.x + f_r - f_l) / 2;
            *p_star = pnew;
            return;
        }
        pold = fmax(state_floor, pnew);
    }
    teal_error("newton solver did not converge (%d)", max_newton);
}

static EulerPrimitive sample(EulerPrimitive left, EulerPrimitive right, double c_l,
                             double c_r, double u_star, double p_star, const double *g,
                             double s)
{
    if (s <= u_star) {
        if (p_star <= left.pressure) {  // left rarefaction
            double s_head = left.velocity.x - c_l;
            if (s <= s_head) {
                return left;
            }

            double c_star = c_l * pow(p_star / left.pressure, g[1]);
            double s_tail = u_star - c_star;
            if (s > s_tail) {
                return (EulerPrimitive){
                    .density = left.density * pow(p_star / left.pressure, 1 / g[0]),
                    .velocity = {.x = u_star},
                    .pressure = p_star,
                };
            }

            double c_fan = g[5] * (c_l + (g[7] * (left.velocity.x - s)));
            return (EulerPrimitive){
                .density = left.density * pow(c_fan / c_l, g[4]),
                .velocity = {.x = g[5] * (c_l + (g[7] * left.velocity.x) + s)},
                .pressure = left.pressure * pow(c_fan / c_l, g[3]),
            };
        }

        // left shock
        double ratio = p_star / left.pressure;
        double s_shock = left.velocity.x - (c_l * sqrt((g[2] * ratio) + g[1]));
        if (s <= s_shock) {
            return left;
        }
        return (EulerPrimitive){
            .density = left.density * (ratio + g[6]) / ((ratio * g[6]) + 1),
            .velocity = {.x = u_star},
            .pressure = p_star,
        };
    }

    if (p_star > right.pressure) {  // right shock
        double ratio = p_star / right.pressure;
        double s_shock = right.velocity.x + (c_r * sqrt((g[2] * ratio) + g[1]));
        if (s >= s_shock) {
            return right;
        }
        return (EulerPrimitive){
            .density = right.density * (ratio + g[6]) / ((ratio * g[6]) + 1),
            .velocity = {.x = u_star},
            .pressure = p_star,
        };
    }

    // right rarefaction
    double s_head = right.velocity.x + c_r;
    if (s >= s_head) {
        return right;
    }

    double c_star = c_r * pow(p_star / right.pressure, g[1]);
    double s_tail = u_star + c_star;
    if (s <= s_tail) {
        return (EulerPrimitive){
            .density = right.density * pow(p_star / right.pressure, 1 / g[0]),
            .velocity = {.x = u_star},
            .pressure = p_star,
        };
    }

    double c_fan = g[5] * (c_r - (g[7] * (right.velocity.x - s)));
    return (EulerPrimitive){
        .density = right.density * pow(c_fan / c_r, g[4]),
        .velocity = {.x = g[5] * (-c_r + (g[7] * right.velocity.x) + s)},
        .pressure = right.pressure * pow(c_fan / c_r, g[3]),
    };
}

EulerPrimitive euler_riemann(EulerPrimitive left, EulerPrimitive right, double gamma,
                             double s)
{
    // gamma and the constants G1 to G8 of Toro's exact Riemann solver
    double g[9] = {
        gamma,
        (gamma - 1) / (2 * gamma),
        (gamma + 1) / (2 * gamma),
        2 * gamma / (gamma - 1),
        2 / (gamma - 1),
        2 / (gamma + 1),
        (gamma - 1) / (gamma + 1),
        (gamma - 1) / 2,
        gamma - 1,
    };

    double c_l = sqrt(gamma * left.pressure / left.density);
    double c_r = sqrt(gamma * right.pressure / right.density);
    if (g[4] * (c_l + c_r) <= (right.velocity.x - left.velocity.x)) {
        teal_error("vacuum state detected in riemann solver");
    }

    double u_star;
    double p_star;
    solve(&u_star, &p_star, left, right, c_l, c_r, g);

    EulerPrimitive solution = sample(left, right, c_l, c_r, u_star, p_star, g, s);
    if (s <= u_star) {
        solution.velocity.y = left.velocity.y;
        solution.velocity.z = left.velocity.z;
    }
    else {
        solution.velocity.y = right.velocity.y;
        solution.velocity.z = right.velocity.z;
    }

    return solution;
}
