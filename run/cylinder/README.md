# Cylinder

Laminar flow around a circular cylinder.
Vortices separate alternately from the upper and the lower side, and form a vortex street behind the cylinder.
The reference is the two-dimensional simulation of Jiang and Cheng (_Journal of Fluid Mechanics 832_, 2017).

## Setup

- Compressible Navier-Stokes equations
- Mach 0.1, Reynolds number 250 based on the diameter
- About 37000 triangles, extruded by one layer and refined towards the cylinder and its wake
- Adiabatic wall on the cylinder, farfield 20 diameters away
- Venkatakrishnan limiter
- Explicit Runge-Kutta scheme until time 100

## Run

The case takes about 12 minutes on 64 cores:

```bash
make run/cylinder/mesh.msh
mpirun -n 64 bin/cylinder/run
python run/cylinder/plot.py
```

## Result

![cylinder](cylinder.svg)

The plot shows the vorticity at the end of the simulation.
The Strouhal number, which is the dimensionless frequency of the vortex street, is 0.205, compared to 0.204 in the reference.
