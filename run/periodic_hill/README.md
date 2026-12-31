# Periodic hill

Laminar flow through a channel with hills at the lower wall that repeat periodically.
The flow separates behind each hill and recirculates in the valley up to the next one.
The case is usually computed at higher Reynolds numbers, where the flow is turbulent.

## Setup

- Compressible Navier-Stokes equations
- Mach 0.1, Reynolds number 100 based on the hill height and the bulk velocity
- 150 x 50 cells, deformed to follow the hills
- Periodic on the left and right, adiabatic wall at the bottom and top
- Source term that drives the flow and keeps the bulk velocity at 1
- Venkatakrishnan limiter
- Implicit Euler until time 100

## Run

```bash
mpirun -n 4 bin/periodic_hill/run
python run/periodic_hill/plot.py
```

## Result

![periodic hill](periodic_hill.svg)

The plot shows the x-velocity and the streamlines.
The flow separates at x = 0.80 and reattaches at x = 8.02, on the slope of the next hill.
The source term keeps the bulk velocity within 0.003% of its target.
