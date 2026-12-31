# Rayleigh-Taylor instability

Heavy fluid on top of a light fluid in a gravity field.
A small vertical velocity disturbs the interface, and the light fluid rises as a bubble while the heavy fluid sinks at the sides.
As long as the disturbance is small, linear theory predicts exponential growth with the rate $\sqrt{A g k}$, where $A = 1/3$ follows from the densities, $g$ is the gravity, and $k$ is the wavenumber of the disturbance.

## Setup

- Compressible Euler equations with gravity as a source term
- Density 2 above and 1 below the interface, gravity 0.1
- 100 x 300 cells, periodic on the left and right, symmetry at the bottom and top
- Venkatakrishnan limiter
- Explicit Runge-Kutta scheme until time 10

## Run

```bash
mpirun -n 4 bin/rayleigh_taylor_instability/run
python run/rayleigh_taylor_instability/plot.py
```

## Result

![Rayleigh-Taylor instability](rayleigh_taylor_instability.svg)

The plots show the density at five times.
Between time 2 and 4, the vertical velocity at the interface grows with a rate of 0.65, which matches the theoretical rate of 0.647.
The flow stays symmetric until the end.
