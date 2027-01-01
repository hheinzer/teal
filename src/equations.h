#pragma once

#include "matrix.h"
#include "mesh.h"

typedef struct Equations Equations;

// Compute the maximum stable time step for a cell given its volume and the projection
// of its faces onto the coordinate planes.
typedef double Timestep(const void *primitive, const double *property, double volume,
                        Vector projection);

// Compute the numerical flux at a face given left/right primitive states and the face
// basis; `basis.x` is the normal, which points from left to right.
typedef void Convective(void *flux, const void *left, const void *right,
                        const double *property, Matrix basis);

// Select a convective flux scheme by name.
typedef Convective *ConvectiveSelect(const char *name);

// Compute the viscous flux at a face given the primitive state, gradient, and face
// geometry.
typedef void Viscous(void *flux, const void *primitive, const void *gradient,
                     const double *property, Matrix basis);

// Select a viscous flux scheme by name.
typedef Viscous *ViscousSelect(const char *name);

// Compute a quantity given location and time; `context` is the primitive state of the
// cell (the inner state at boundaries), or `0` for initial conditions.
typedef void Compute(void *, const double *property, Vector center, double time,
                     const void *context);

// Compute the outer (ghost) primitive state from the inner state and the face basis;
// `context` is the pointer passed to `equations_set_boundary_condition`.
typedef void Boundary(void *outer, const void *inner, const double *property,
                      Matrix basis, const void *context);

// Select a boundary condition by name.
typedef Boundary *BoundarySelect(const char *name);

// Convert the state of a cell between primitive and conserved variables.
typedef void Convert(void *, const void *, const double *property);

// Pre-pass called once per derivative evaluation before per-cell source terms.
typedef void Prepare(const Equations *, const void *primitive);

typedef struct {
    Timestep *compute;
} EquationsTimestep;

typedef struct {
    String name;
    Convective *flux;
    ConvectiveSelect *select;
} EquationsConvective;

typedef struct {
    String name;
    Viscous *flux;
    ViscousSelect *select;
} EquationsViscous;

typedef struct {
    int kind;
    String name;
    double *parameter;
} EquationsLimiter;

typedef struct {
    int num;
    String *name;
    Compute **compute;
    Boundary **condition;
    const void **context;
    BoundarySelect *select;
} EquationsBoundary;

typedef struct {
    int num;
    int stride;
    String *name;
    int *dimension;
    void *data;
    union {
        Convert *convert;
        Compute *compute;
    } func;
} EquationsVariables;

typedef struct {
    int num;
    String *name;
    double *data;
} EquationsProperties;

typedef struct {
    Compute *compute;
    Prepare *prepare;
} EquationsSource;

struct Equations {
    const Mesh *mesh;
    String name;
    int space_order;
    EquationsTimestep timestep;
    EquationsConvective convective;
    EquationsViscous viscous;
    EquationsLimiter limiter;
    EquationsBoundary boundary;
    EquationsVariables primitive;
    EquationsVariables conserved;
    EquationsVariables reference;
    EquationsProperties properties;
    EquationsSource source;
};

// Create an equation system without variables and properties; the select callbacks are
// optional.
Equations *equations_create(const Mesh *mesh, const char *name, Timestep *timestep,
                            ConvectiveSelect *convective, ViscousSelect *viscous,
                            BoundarySelect *boundary);

// Register `num` primitive variables with names, dimensions, and a
// conserved-to-primitive callback.
void equations_create_primitive(Equations *eqns, const char **name,
                                const int *dimension, Convert *convert, int num);

// Register `num` conserved variables with names, dimensions, and a
// primitive-to-conserved callback.
void equations_create_conserved(Equations *eqns, const char **name,
                                const int *dimension, Convert *convert, int num);

// Register a reference solution callback for error norms and output files; call after
// `equations_create_primitive`.
void equations_create_reference(Equations *eqns, Compute *compute);

// Register `num` physical properties with names and values.
void equations_create_properties(Equations *eqns, const char **name,
                                 const double *property, int num);

// Set the spatial order of the reconstruction (1 or 2); viscous fluxes need order 2.
void equations_set_space_order(Equations *eqns, int space_order);

// Select the convective flux scheme by name.
void equations_set_convective_flux(Equations *eqns, const char *name);

// Select the viscous flux scheme by name; `0` switches it off.
void equations_set_viscous_flux(Equations *eqns, const char *name);

// Select the gradient limiter by name, "barth jespersen" (alias "minmod") or
// "venkatakrishnan"; `0` switches it off. Only "venkatakrishnan" uses the coefficient,
// larger values limit less.
void equations_set_limiter(Equations *eqns, const char *name, double coefficient);

// Set the boundary condition for an entity by name; "custom" uses `compute` instead.
// Other conditions receive `context`, e.g. the farfield state, which is not copied.
void equations_set_boundary_condition(Equations *eqns, const char *entity,
                                      const char *name, Compute *compute,
                                      const void *context);

// Set the initial condition for an entity; pass either `compute` or a constant state
// `initial`, not both.
void equations_set_initial_condition(Equations *eqns, const char *entity,
                                     Compute *compute, const void *initial);

// Set the value of a physical property by name, e.g. "heat capacity ratio".
void equations_set_property(Equations *eqns, const char *name, double property);

// Set the source term callback for the conserved variables and optionally a prepare
// function.
void equations_set_source(Equations *eqns, Compute *compute, Prepare *prepare);

// Print a summary of the equation system.
void equations_summary(const Equations *eqns);

// Return the minimum stable time step over all inner cells of all ranks.
double equations_timestep(const Equations *eqns, const void *primitive);

// Set the ghost cells at the boundaries using the inner state at the cell centers.
void equations_boundary(const Equations *eqns, void *primitive, double time);

// Set the ghost cells at the boundaries using the inner state reconstructed at the
// boundary faces.
void equations_boundary_face(const Equations *eqns, void *primitive,
                             const void *gradient, double time);

// Compute cell-centered gradients of primitive variables; the ghost cells at the
// boundaries must be set, those of periodic sides and neighboring ranks are updated.
void equations_gradient(const Equations *eqns, void *primitive, void *gradient);

// Apply the selected limiter to the gradients in-place.
void equations_limiter(const Equations *eqns, const void *primitive, void *gradient);

// Compute the time derivative of the conserved variables, including source terms;
// updates the ghost cells of `primitive`.
void equations_derivative(const Equations *eqns, void *primitive, void *derivative,
                          double time);

// Compute the volume-weighted L2 norm of the derivative for each conserved variable.
void equations_residual(const Equations *eqns, const void *derivative, void *residual);

// Compute the volume-weighted average of primitive variables over a named inner entity.
void equations_average(const Equations *eqns, const char *entity, const void *primitive,
                       void *average);

// Compute the convective and viscous fluxes per unit area at the local faces of a named
// boundary entity, positive out of the domain; updates the ghost cells of `primitive`.
void equations_flux(const Equations *eqns, const char *entity, void *primitive,
                    void *convective, void *viscous, double time);

// Compute the volume-weighted L2 error norm against the reference solution for each
// primitive variable.
void equations_norm(const Equations *eqns, void *norm, double time);

// Write primitive variables and optional reference solution to `<prefix>_<index>.hdf`,
// which links to the file written by `mesh_write`.
void equations_write(const Equations *eqns, const char *prefix, double time, int index);

// Read time, properties, and primitive variables from an output file; each cell takes
// the values of the nearest cell in the file, so the mesh can differ.
void equations_read(const Equations *eqns, const char *fname, double *time);

// Release all equation system resources.
void equations_destroy(Equations *eqns);
