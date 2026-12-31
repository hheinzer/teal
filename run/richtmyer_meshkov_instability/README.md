# Richtmyer-Meshkov instability

Shock that hits a curved interface between a heavy gas and a light gas.
The pressure gradient of the shock and the density gradient of the interface are not aligned, which creates vorticity.
The interface then keeps deforming on its own: the heavy gas shoots into the light gas as a jet, and rolls up into a mushroom shape.

## Setup

- Compressible Euler equations
- Density 1 on the left and 0.25 on the right of the interface, which has the shape of a cosine
- Slab with density 4.22 and pressure 4.9 on the left, which creates the shock
- 400 x 100 cells
- Supersonic outflow on the left and right, symmetry at the bottom and top
- Venkatakrishnan limiter
- Explicit Runge-Kutta scheme until time 300

## Run

```bash
mpirun -n 4 bin/richtmyer_meshkov_instability/run
python run/richtmyer_meshkov_instability/plot.py
```

## Result

![Richtmyer-Meshkov instability](richtmyer_meshkov_instability.svg)

The plots show the density at six times, after the shock has passed the interface.
There is no reference solution, but the flow stays symmetric until the end.
