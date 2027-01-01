#pragma once

#include "equations.h"

typedef struct Simulation Simulation;

// Advance the solution by one time step of at most `max_step`; returns the step size
// before applying this limit.
typedef double Advance(const Equations *eqns, double *time, void *residual,
                       double max_step, double courant, const void *context);

// Evaluate the current solution during the simulation.
typedef void Monitor(const Simulation *sim, double time);

typedef struct {
    double max;
    double out;
} SimulationTime;

typedef struct {
    int max;
    int out;
} SimulationIter;

typedef struct {
    String condition;
    int variable;
    double threshold;
} SimulationTermination;

typedef struct {
    int space_order;
    int num_stages;
} RungeKutta;

typedef struct {
    double newton_tolerance;
    double krylov_tolerance;
    int krylov_dimension;
} NewtonKrylov;

typedef struct {
    String name;
    double courant;
    void *context;
    Advance *method;
} SimulationAdvance;

typedef struct {
    Monitor *method;
    int iter;
} SimulationMonitor;

struct Simulation {
    const Equations *eqns;
    String prefix;
    SimulationTime time;
    SimulationIter iter;
    SimulationTermination termination;
    SimulationAdvance advance;
    SimulationMonitor monitor;
};

// Create a simulation driver bound to an equation system with an output file prefix; an
// empty prefix disables output files.
Simulation *simulation_create(const Equations *eqns, const char *prefix);

// Set the maximum simulation time (physical).
void simulation_set_max_time(Simulation *sim, double time);

// Set the output interval in simulation time (physical).
void simulation_set_out_time(Simulation *sim, double time);

// Set the maximum number of time steps; a restart counts from zero.
void simulation_set_max_iter(Simulation *sim, int iter);

// Set the output interval in time steps.
void simulation_set_out_iter(Simulation *sim, int iter);

// Stop the simulation once a residual falls below a threshold; select the residual by
// name, e.g. "density", "momentum-x", or "maximum".
void simulation_set_termination(Simulation *sim, const char *condition,
                                double threshold);

// Select the time advancement scheme by name with a Courant number: "euler", "lserk",
// or "implicit euler". Pass `RungeKutta` or `NewtonKrylov` options for the last two as
// `context`, or `0` for the defaults.
void simulation_set_advance(Simulation *sim, const char *name, double courant,
                            const void *context);

// Call a monitor function at the start and then every `iter` time steps.
void simulation_set_monitor(Simulation *sim, Monitor *monitor, int iter);

// Print a summary of the simulation configuration.
void simulation_summary(const Simulation *sim);

// Run the simulation until a limit, convergence, or a signal (`SIGINT`, `SIGTERM`, or
// `SIGUSR1`) stops it; returns the final time.
double simulation_run(Simulation *sim);

// Release all simulation resources.
void simulation_destroy(Simulation *sim);
