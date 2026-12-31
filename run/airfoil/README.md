# Airfoil

Inviscid flow around two airfoils, compared with the pressure distribution of XFOIL.
For the NACA 0012, there are also measurements by Ladson et al. and by Gregory and O'Reilly.

## Setup

- Compressible Euler equations
- NACA 2312 at Mach 0.5 and 3° angle of attack
- NACA 0012 at Mach 0.3 and 10° angle of attack
- About 13000 triangles, extruded by one layer, with 200 points on each side of the airfoil
- Slip wall on the airfoil, farfield at the outer boundary
- Venkatakrishnan limiter
- Implicit Euler until the residual of the density drops below 1e-5

## Run

```bash
make run/airfoil/naca2312.msh run/airfoil/naca0012.msh

mpirun -n 4 bin/airfoil/run run/airfoil/naca2312.msh 0.5 3
python run/airfoil/plot.py bin/airfoil/run_polar_3.h5 run/airfoil/naca2312_*.dat \
    -o run/airfoil/naca2312.svg

mpirun -n 4 bin/airfoil/run run/airfoil/naca0012.msh 0.3 10
python run/airfoil/plot.py bin/airfoil/run_polar_10.h5 run/airfoil/naca0012_*.dat \
    -o run/airfoil/naca0012.svg
```

## Result

![NACA 2312](naca2312.svg)

![NACA 0012](naca0012.svg)

The plots show the pressure coefficient on the airfoil.
The normal force, which follows from the pressure, is 4% smaller than that of XFOIL for the NACA 2312, and 5% smaller for the NACA 0012.
The largest difference is the suction peak at the nose of the NACA 0012, which is lower than that of XFOIL.
The measured suction is weaker, which is expected because the computation neglects friction.
The drag should be zero in inviscid subsonic flow, so the computed drag is a measure of the numerical error.
