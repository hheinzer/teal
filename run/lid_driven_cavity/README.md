# Lid-driven cavity

Laminar flow in a square cavity, in which the lid moves to the right with constant velocity.
The lid drags the fluid along and creates a large vortex, with small secondary vortices in the lower corners.
The reference is the incompressible solution of Ghia, Ghia, and Shin (_Journal of Computational Physics 48_, 1982).

## Setup

- Compressible Navier-Stokes equations
- Mach 0.1, Reynolds number 100 based on the lid velocity and the side length
- 100 x 100 cells, refined towards the walls
- Moving wall at the top as a custom boundary condition, adiabatic walls at all other sides
- Venkatakrishnan limiter
- Implicit Euler for 10000 iterations

## Run

```bash
mpirun -n 4 bin/lid_driven_cavity/run
python run/lid_driven_cavity/plot.py
```

## Result

![lid-driven cavity](lid_driven_cavity.svg)

The left plot shows the velocity magnitude and the streamlines.
The other two plots show the x-velocity along the vertical centerline and the y-velocity along the horizontal centerline.
They differ from the reference by at most 0.003 and 0.008, relative to a lid velocity of 1.
