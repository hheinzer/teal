#pragma once

#include "simulation.h"

// Compute the L2 error norm against the reference solution at the given time.
void analysis_error(const Simulation *sim, double time, void *norm);
