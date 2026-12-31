# Double Mach reflection

Mach 10 shock that hits a wall at an angle of 60°, proposed by Woodward and Colella (_Journal of Computational Physics 54_, 1984).
The reflection creates two Mach stems, two triple points, and a jet along the wall.
There is no exact solution, but the case is a common test for the resolution of shock-capturing schemes.

## Setup

- Compressible Euler equations
- 1040 x 320 cells
- Slip wall at the bottom for x > 1/6
- Exact motion of the undisturbed shock at the top
- Explicit Runge-Kutta scheme until time 0.2

## Run

```bash
mpirun -n 4 bin/double_mach_reflection/run
python run/double_mach_reflection/plot.py
```

## Result

![double Mach reflection](double_mach_reflection.svg)

The upper plot shows the density, the lower plot 30 density contours between 1.731 and 20.92.
The undisturbed shock is at its exact position to within one cell.
