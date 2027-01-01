# Sine wave

Density wave that moves diagonally through a periodic box.
The wave is a manufactured solution: it is prescribed, and the source terms that turn it into an exact solution of the Euler and Navier-Stokes equations are derived with `euler.py` and `navierstokes.py`.
The cases measure the order of accuracy of the solver.

## Setup

- Compressible Euler and Navier-Stokes equations
- Constant velocity of 1 in each direction, density $2 + 0.1 \sin(\pi (x + y + z) - 2 \pi t)$
- Dynamic viscosity 0.1 for the Navier-Stokes equations
- 10, 20 and 40 cells per direction, periodic in all directions
- Venkatakrishnan limiter
- Explicit Runge-Kutta scheme until time 1

## Run

The number of cells per direction is optional, the default is 50:

```bash
mpirun -n 4 bin/sinewave/euler 40
mpirun -n 4 bin/sinewave/navierstokes 40
python run/sinewave/plot.py
```

The script runs both cases with 10, 20, and 40 cells per direction if they have no results yet.

## Result

![sinewave](sinewave.svg)

The plot shows the root mean square error of density, velocity, and pressure at the end of the simulation.
The error decreases with second order, which is the expected order of the scheme.
Between the two finest meshes, the measured order is between 1.9 and 2.0 for all variables.
