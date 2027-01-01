#pragma once

#include "equations.h"
#include "simulation.h"
#include "teal.h"  // IWYU pragma: export

typedef struct {
    double density;
    Vector velocity;
    double pressure;
} EulerPrimitive;

typedef struct {
    double density;
    Vector momentum;
    double energy;
} EulerConserved;

enum EulerProperty {
    EULER_HEAT_CAPACITY_RATIO,
};

Timestep euler_timestep;
ConvectiveSelect euler_convective;
BoundarySelect euler_boundary;
Convert euler_primitive, euler_conserved;

// Create an Euler equation system; uses second order, the "hllc" flux, and the
// "barth jespersen" limiter by default.
Equations *euler_create(const Mesh *mesh);

// Solve the exact Riemann problem for the Euler equations in x-direction and return the
// state at `s`, the distance from the initial jump divided by time.
EulerPrimitive euler_riemann(EulerPrimitive left, EulerPrimitive right, double gamma,
                             double s);
