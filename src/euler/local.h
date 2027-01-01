#pragma once

#include "euler.h"

typedef struct {
    double density;
    Vector velocity;
    double pressure;
    Vector momentum;
    double energy;
} Euler;

// Convert a primitive state to the coordinate system of a face.
Euler global_to_local(const EulerPrimitive *global, const double *property,
                      Matrix basis);
