# Kelvin-Helmholtz instability

Shear flow between a heavy fluid and a light fluid that move in opposite directions.
A small vertical velocity disturbs the interfaces, which then roll up into vortices.
There is no reference solution, because the smallest vortices depend on the mesh.

## Setup

- Compressible Euler equations
- Density 2 and velocity 0.5 in the middle, density 1 and velocity -0.5 above and below
- Uniform pressure of 2.5
- 256 x 256 cells, periodic in all directions
- Venkatakrishnan limiter
- Explicit Runge-Kutta scheme until time 1

## Run

```bash
mpirun -n 4 bin/kelvin_helmholtz_instability/run
python run/kelvin_helmholtz_instability/plot.py
```

## Result

![Kelvin-Helmholtz instability](kelvin_helmholtz_instability.svg)

The plots show the density at four times.
The vortices grow, and neighboring vortices start to merge.
Mass, momentum, and energy are conserved to machine precision.
