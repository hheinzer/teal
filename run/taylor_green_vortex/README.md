# Taylor-Green vortex

Decay of a periodic array of vortices, which break up into smaller and smaller vortices until the flow is turbulent.
The reference is a simulation with the high-order code FLEXI on 512³ points (Kurz et al., _[GALÆXI Validation: Taylor-Green Vortex](https://doi.org/10.18419/darus-4139)_, 2024, CC BY 4.0).

## Setup

- Compressible Navier-Stokes equations
- Mach 0.1, Reynolds number 1600
- Cube with 64³, 128³, 256³ and 512³ cells, periodic in all directions
- No limiter
- Explicit Runge-Kutta scheme until time 10

## Run

The first argument is the number of cells per direction.
The case takes about 2 minutes on 32 cores with 64³ cells, 4 minutes on 256 cores with 128³ cells, 30 minutes on 512 cores with 256³ cells, and 4.5 hours on 1024 cores with 512³ cells:

```bash
mpirun -n 32 bin/taylor_green_vortex/run 64
mpirun -n 256 bin/taylor_green_vortex/run 128
mpirun -n 512 bin/taylor_green_vortex/run 256
mpirun -n 1024 bin/taylor_green_vortex/run 512
python run/taylor_green_vortex/plot.py
```

With a second argument, the run stops after that number of time steps, which is used to measure the performance.

## Result

![taylor green vortex](taylor_green_vortex.svg)

The plots show the average kinetic energy, and the rate at which it decreases.
On a coarse mesh, the small vortices are not resolved, and the energy decreases too early.
With more cells, the results approach the reference.
The largest difference in energy, relative to the initial energy, is 24% with 64³ cells, 10% with 128³ cells, 3% with 256³ cells and 0.6% with 512³ cells.
