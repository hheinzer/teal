# Forward-facing step

Supersonic flow in a channel with a step, proposed by Woodward and Colella (_Journal of Computational Physics 54_, 1984).
The step creates a bow shock, which forms a Mach stem at the upper wall and is then reflected between the walls.
There is no exact solution, but the case is a common test for the resolution of shock-capturing schemes.

## Setup

- Compressible Euler equations
- Mach 3 inflow on the left, supersonic outflow on the right
- 600 x 200 cells, without the step of height 0.2 at x = 0.6
- Slip wall at the bottom and on the step, symmetry at the top
- Explicit Runge-Kutta scheme until time 2

## Run

```bash
make run/forward_facing_step/mesh.msh
mpirun -n 4 bin/forward_facing_step/run
python run/forward_facing_step/plot.py
```

## Result

![forward-facing step](forward_facing_step.svg)

The upper plot shows the density, the lower plot 30 density contours.
The pressure at the bottom of the step is 11.9, compared to 12.1 for a steady normal shock.
