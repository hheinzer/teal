# Blunt body

Hypersonic flow towards a cylinder, which creates a detached bow shock.
Some fluxes, such as the Roe flux, are unstable if a strong shock is aligned with the mesh.
The shock then bulges forward at the nose, which is known as the carbuncle phenomenon (Quirk, _International Journal for Numerical Methods in Fluids 18_, 1994).

## Setup

- Compressible Euler equations
- Mach 10
- 60 x 320 cells around the front of a cylinder with radius 1, up to 75° from the nose on both sides
- Slip wall on the cylinder, supersonic inflow at the outer boundary, supersonic outflow on both sides
- First order in space
- Explicit Euler scheme until time 5, at which the HLLE solution is steady

## Run

The flux is optional, the default is `hlle`:

```bash
mpirun -n 4 bin/blunt_body/run hlle
mpirun -n 4 bin/blunt_body/run roe
python run/blunt_body/plot.py
```

## Result

![blunt body](blunt_body.svg)

The plots show the density with the HLLE flux and with the Roe flux.
The HLLE flux gives a smooth shock, while the solution with the Roe flux is wrong.

|                           | teal (HLLE) | reference |
| ------------------------- | ----------- | --------- |
| stagnation pressure       | 127.5       | 129.2     |
| distance of the bow shock | 0.410       | 0.404     |

The reference for the stagnation pressure is exact, and that for the distance is a correlation of measurements by Billig (_Journal of Spacecraft and Rockets 4_, 1967).
