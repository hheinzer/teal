# Explosion

Multi-dimensional version of the Sod shock tube, in which a cylinder (2D) or a sphere (3D) of gas with high density and pressure expands into gas at rest.
A shock and a contact discontinuity travel outwards, and a rarefaction wave travels towards the center.
The flow only depends on the distance $r$ from the center.
The reference is therefore a one-dimensional simulation on a fine mesh with a geometric source term proportional to $\alpha / r$, where $\alpha$ is 0 for a plane, 1 for a cylinder, and 2 for a sphere.

## Setup

- Compressible Euler equations
- Density and pressure of 1 inside of the radius 0.4, density 0.125 and pressure 0.1 outside
- 100 cells per direction in 2D and 3D, 1000 cells in 1D
- Symmetry at the center in 1D, supersonic outflow at all other boundaries
- Explicit Runge-Kutta scheme

## Run

The argument of the 1D case is $\alpha$, the default is 0:

```bash
bin/explosion/1D 2
mpirun -n 4 bin/explosion/2D
mpirun -n 4 bin/explosion/3D
python run/explosion/plot.py
```

The script runs all cases that have no results yet.

## Result

![explosion](explosion.svg)

The plot shows the solution along the diagonal of the domain.
The 2D and 3D solutions match the 1D solutions with $\alpha = 1$ and $\alpha = 2$.
The largest differences are at the shock and at the velocity peak, which are smeared on the coarser meshes.
