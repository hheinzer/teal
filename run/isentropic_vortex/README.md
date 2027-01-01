# Isentropic vortex

Vortex that is carried diagonally through a periodic box by a uniform flow.
It is an exact solution of the Euler equations, in which the vortex moves without changing its shape.
At the end of the simulation, it has crossed the box once and is back at its initial position.
The case measures the order of accuracy of the solver.

## Setup

- Compressible Euler equations
- Vortex of strength 5 in a uniform flow with a velocity of 1 in both directions
- 32 x 32, 64 x 64 and 128 x 128 cells on a box with side length 10, periodic in all directions
- Explicit Runge-Kutta scheme until time 10

## Run

The number of cells per direction is optional, the default is 256:

```bash
mpirun -n 4 bin/isentropic_vortex/run 128
python run/isentropic_vortex/plot.py
```

The script runs the case with 32, 64, and 128 cells per direction if there are no results yet.

## Result

![isentropic vortex](isentropic_vortex.svg)

The left plot shows the density at the end of the simulation on the finest mesh.
The right plot shows the root mean square error of density, x-velocity, and pressure.
The error decreases with second order, which is the expected order of the scheme.
