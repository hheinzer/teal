#pragma once

#include "simulation.h"

// Solve the linear system `(I - step * J) * increment = -residual` of a Newton step,
// where `J` is the Jacobian of `derivative`, approximated by finite differences with a
// step size proportional to `fd_scale`; `norm` is the L2 norm of `residual`.
void gmres(const Equations *eqns, const void *conserved, const void *derivative,
           const void *residual, void *increment, double time, double step, double norm,
           double fd_scale, const NewtonKrylov *context);
