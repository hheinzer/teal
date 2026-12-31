# Riemann problems

One-dimensional Euler equations with two constant states that are separated by a discontinuity.
The exact solution consists of shocks, contact discontinuities, and rarefaction waves, and is computed by an exact Riemann solver.
The cases are the Sod shock tube and the five tests of Toro (_Riemann Solvers and Numerical Methods for Fluid Dynamics_).

| case  | problem                                               |
| ----- | ----------------------------------------------------- |
| sod   | shock tube                                            |
| toro1 | shock tube with a sonic point in the rarefaction wave |
| toro2 | two rarefaction waves with a near vacuum in between   |
| toro3 | very strong shock                                     |
| toro4 | collision of two strong shocks                        |
| toro5 | very strong shock with a nearly stationary contact    |

## Setup

- Compressible Euler equations
- 100 cells
- Supersonic outflow at both ends
- Explicit Runge-Kutta scheme

## Run

The flux and the spatial order are optional, the default is `hllc 2`:

```bash
bin/riemann/sod hllc 2
python run/riemann/plot.py
```

The script runs all cases with all fluxes and both orders, and writes a comparison to `bin/riemann/riemann.pdf`.

## Result

![riemann](riemann.svg)

The plot shows the second-order solution with the HLLC flux.
All waves are at the correct position, and discontinuities are smeared over a few cells.
The narrow density peak of toro3 is therefore not fully resolved with 100 cells.
The strong shocks of the last three cases cause small oscillations.
