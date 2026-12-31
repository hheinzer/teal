# Blasius boundary layer

Laminar boundary layer on a flat plate.
Without a pressure gradient, all velocity profiles collapse onto a single curve, which is the solution of the Blasius equation $2 f''' + f f'' = 0$.

## Setup

- Compressible Navier-Stokes equations
- Mach 0.1, Reynolds number 10000 based on the plate length
- 75 x 75 cells, refined towards the plate and its leading edge
- Uniform inflow on the left, pressure outflow on the right and at the top
- Slip wall in front of the plate, adiabatic wall on the plate
- Venkatakrishnan limiter
- Implicit Euler until the residual of the x-momentum drops below 1e-5

## Run

```bash
mpirun -n 4 bin/blasius/run
python run/blasius/plot.py
```

## Result

![blasius](blasius.svg)

The upper plot shows the velocity magnitude, the lower plot the velocity profile at the end of the plate.
The velocity differs from the Blasius solution by at most 1.3%.
The boundary layer displaces the outer flow, which is therefore up to 1.2% faster than the inflow.
The Blasius solution neglects this effect.
