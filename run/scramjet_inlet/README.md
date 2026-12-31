# Scramjet inlet

Supersonic flow through the inlet of a scramjet engine, which compresses the air without moving parts.
The walls turn the flow and create oblique shocks, which are reflected several times and slow the flow down.
The first shocks do not interact with each other, and are given exactly by the oblique shock relations.

## Setup

- Compressible Euler equations
- Mach 3 inflow on the left, supersonic outflow on the right
- About 52000 triangles, extruded by one layer
- Slip wall at the bottom, at the top, and on the body
- Explicit Runge-Kutta scheme until time 5

## Run

```bash
make run/scramjet_inlet/mesh.msh
mpirun -n 4 bin/scramjet_inlet/run
python run/scramjet_inlet/plot.py
```

## Result

![scramjet inlet](scramjet_inlet.svg)

The plots show the pressure and the Mach number.
Behind the first shocks, both match the exact solution:

|                              | pressure (teal) | pressure (exact) | Mach (teal) | Mach (exact) |
| ---------------------------- | --------------- | ---------------- | ----------- | ------------ |
| shock at the upper wall      | 1.608           | 1.609            | 2.680       | 2.680        |
| reflected at the body        | 2.480           | 2.480            | 2.396       | 2.396        |
| shock at the lower body side | 2.474           | 2.474            | 2.363       | 2.362        |
| reflected at the lower wall  | 5.266           | 5.263            | 1.848       | 1.850        |
