#pragma once

#include "simulation.h"

// Compute the L2 error norm against the reference solution at the given time.
void analysis_error(const Simulation *sim, double time, void *norm);

// Compute pressure/friction distributions and lift/drag coefficients for an airfoil
// entity.
void analysis_polar(const Simulation *sim, const char *entity, const void *reference,
                    double length, double time);
