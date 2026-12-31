# Backward-facing step

Laminar flow in a channel that suddenly doubles its height.
The flow separates at the step and creates a large vortex behind it, followed by a second vortex at the upper wall.
The reference is the range of published incompressible solutions, for example by Gartling (_International Journal for Numerical Methods in Fluids 11_, 1990) and Erturk (_Computers & Fluids 37_, 2008).

## Setup

- Compressible Navier-Stokes equations
- Mach 0.1, Reynolds number 800 based on the mean inflow velocity and twice the step height
- 600 x 40 cells, with a channel length of 60 step heights
- Parabolic inflow above the step, pressure outflow on the right, adiabatic wall everywhere else
- Venkatakrishnan limiter
- Implicit Euler until the residual of the x-momentum drops below 1e-5

## Run

The case takes about 7 minutes on 32 cores:

```bash
mpirun -n 32 bin/backward_facing_step/run
python run/backward_facing_step/plot.py
```

## Result

![backward-facing step](backward_facing_step.svg)

The plot shows the x-velocity and the streamlines in the first half of the channel.
The y-axis is stretched.
The vortex lengths are given in step heights:

|                            | teal  | published     |
| -------------------------- | ----- | ------------- |
| length of the lower vortex | 11.93 | 11.48 - 12.20 |
| length of the upper vortex | 11.25 | 10.60 - 11.52 |
