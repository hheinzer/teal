#pragma once

#include "simulation.h"

// Compute and print the L2 error norm against the reference solution at the given time;
// `norm` can be `0`.
void analysis_error(const Simulation *sim, double time, void *norm);

// Compute pressure/friction distributions and lift/drag coefficients for an airfoil
// entity, print the coefficients, and write everything to `<prefix>_polar_<angle>.h5`,
// where the angle of attack is in degrees. `reference` is the primitive state of the
// freestream, `length` is the chord length (in 3D the wing area).
void analysis_polar(const Simulation *sim, const char *entity, const void *reference,
                    double length, double time);
