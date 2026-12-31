#include <assert.h>
#include <string.h>

#include "advance.h"
#include "simulation.h"
#include "teal.h"

void simulation_set_max_time(Simulation *sim, double time)
{
    assert(sim && time > 0);
    sim->time.max = time;
}

void simulation_set_out_time(Simulation *sim, double time)
{
    assert(sim && time > 0);
    sim->time.out = time;
}

void simulation_set_max_iter(Simulation *sim, int iter)
{
    assert(sim && iter > 0);
    sim->iter.max = iter;
}

void simulation_set_out_iter(Simulation *sim, int iter)
{
    assert(sim && iter > 0);
    sim->iter.out = iter;
}

static int component_index(const char *suffix, int dimension)
{
    if (dimension == 1) {
        return suffix[0] ? -1 : 0;
    }
    static const char *component[] = {"-x", "-y", "-z"};
    for (int i = 0; i < dimension && i < 3; i++) {
        if (!strcmp(suffix, component[i])) {
            return i;
        }
    }
    return -1;
}

void simulation_set_termination(Simulation *sim, const char *condition,
                                double threshold)
{
    assert(sim && condition && threshold > 0);

    strcpy(sim->termination.condition, condition);
    sim->termination.threshold = threshold;

    if (!strcmp(condition, "maximum")) {
        sim->termination.variable = -1;
        return;
    }

    int num = sim->eqns->conserved.num;
    int *dimension = sim->eqns->conserved.dimension;
    String *name = sim->eqns->conserved.name;

    for (int i = 0, j = 0; i < num; j += dimension[i++]) {
        size_t len = strlen(name[i]);
        if (!strncmp(name[i], condition, len)) {
            int idx = component_index(&condition[len], dimension[i]);
            if (idx >= 0) {
                sim->termination.variable = j + idx;
                return;
            }
        }
    }
    teal_error("invalid termination condition (%s)", condition);
}

void simulation_set_advance(Simulation *sim, const char *name, double courant,
                            const void *context_)
{
    assert(sim && name && courant > 0);

    strcpy(sim->advance.name, name);
    sim->advance.courant = courant;

    teal_free(sim->advance.context);
    sim->advance.context = 0;

    if (!strcmp(name, "euler")) {
        sim->advance.method = euler;
        return;
    }
    if (!strcmp(name, "lserk")) {
        RungeKutta *context = teal_calloc(1, sizeof(*context));
        if (context_) {
            memcpy(context, context_, sizeof(*context));
        }
        else {
            context->space_order = sim->eqns->space_order;
            context->num_stages = sim->eqns->space_order + 1;
        }
        if (!(1 <= context->space_order && context->space_order <= 3)) {
            teal_error("invalid space order (%d)", context->space_order);
        }
        if (!(1 <= context->num_stages && context->num_stages <= 6)) {
            teal_error("invalid number of stages (%d)", context->num_stages);
        }
        sim->advance.context = context;
        sim->advance.method = lserk;
        return;
    }
    if (!strcmp(name, "implicit euler")) {
        NewtonKrylov *context = teal_calloc(1, sizeof(*context));
        if (context_) {
            memcpy(context, context_, sizeof(*context));
        }
        else {
            context->newton_tolerance = 0.1;
            context->krylov_tolerance = 0.3;
            context->krylov_dimension = 32;
        }
        if (context->newton_tolerance <= 0) {
            teal_error("invalid newton tolerance (%g)", context->newton_tolerance);
        }
        if (context->krylov_tolerance <= 0) {
            teal_error("invalid krylov tolerance (%g)", context->krylov_tolerance);
        }
        if (context->krylov_dimension <= 0) {
            teal_error("invalid krylov dimension (%d)", context->krylov_dimension);
        }
        sim->advance.context = context;
        sim->advance.method = implicit_euler;
        return;
    }
    teal_error("invalid advance method (%s)", name);
}

void simulation_set_monitor(Simulation *sim, Monitor *monitor, int iter)
{
    assert(sim && monitor && iter > 0);
    sim->monitor.method = monitor;
    sim->monitor.iter = iter;
}
