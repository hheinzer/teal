# Sphere

Flow around a sphere.
The wake is unsteady and sheds hairpin-shaped vortices.
The reference is the simulation of Wang, Triantafyllou and Karniadakis at the same Mach and Reynolds number ([arXiv:2612.00777](https://arxiv.org/abs/2612.00777), 2026).

## Setup

- Compressible Navier-Stokes equations
- Mach 0.3, Reynolds number 1000 based on the diameter
- About 7.8 million tetrahedra, refined towards the sphere and its wake
- Adiabatic wall on the sphere, farfield 5 diameters away at the front and the sides, and 25 diameters at the back
- Explicit Runge-Kutta scheme until time 100

## Run

The case takes about 42 hours on 1024 cores:

```bash
make run/sphere/mesh.msh
mpirun -n 1024 bin/sphere/run
python run/sphere/plot.py
```

## Result

![sphere](sphere.svg)

The plots show the vorticity in the middle plane at the end of the simulation, and the drag coefficient over time.
The wake is unsteady, so it is not symmetric at a single moment, but its average over time is.
The average drag coefficient from time 50 on is 0.500 (0.365 from pressure and 0.135 from friction), compared to 0.475 (0.347 and 0.128) in the reference.
