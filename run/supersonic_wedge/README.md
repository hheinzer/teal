# Supersonic wedge

Supersonic flow over a triangular airfoil with a flat lower side.
Oblique shocks at the leading edge compress the flow on both sides, and an expansion fan at the upper corner accelerates it again.
The pressure is constant on each of the three sides, and is given exactly by the oblique shock relations and the Prandtl-Meyer expansion.

## Setup

- Compressible Euler equations
- Mach 3, angle of attack 5°
- Airfoil with a chord of 2 and a height of 0.2
- About 15000 triangles, extruded by one layer
- Supersonic inflow on the left and at the bottom, supersonic outflow on the right and at the top
- Explicit Runge-Kutta scheme for 5000 iterations

## Run

```bash
make run/supersonic_wedge/mesh.msh
mpirun -n 4 bin/supersonic_wedge/run
python run/supersonic_wedge/plot.py
```

## Result

![supersonic wedge](supersonic_wedge.svg)

The left plot shows the pressure, with the exact shock angles as dashed lines.
The right plot shows the pressure coefficient on the airfoil, which matches the exact solution except for a few cells behind the leading edge and the upper corner.

|                  | teal   | exact  |
| ---------------- | ------ | ------ |
| lift coefficient | 0.0826 | 0.0832 |
| drag coefficient | 0.0288 | 0.0290 |
