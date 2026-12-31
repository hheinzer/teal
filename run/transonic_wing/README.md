# Transonic wing

Inviscid flow over the ONERA M6 wing, a swept wing without twist and with a symmetric airfoil.
On the upper side, the flow becomes supersonic and forms two shocks, which merge towards the tip.
The reference is the pressure that Schmitt and Charpin measured in seven sections along the span (AGARD AR-138, 1979).

## Setup

- Compressible Euler equations
- Mach 0.8395, angle of attack 3.06°
- About 370000 tetrahedra, refined towards the wing
- Slip wall on the wing, symmetry at the root, farfield at a distance of 10 root chords
- Explicit Runge-Kutta scheme until time 100

## Run

The case takes about two hours on 64 cores:

```bash
make run/transonic_wing/mesh.msh
mpirun -n 64 bin/transonic_wing/run
python run/transonic_wing/plot.py
```

## Result

![transonic wing](transonic_wing.svg)

The plots show the pressure coefficient in the seven sections, from the root (z/b = 0) to the tip (z/b = 1).
The picture at the bottom right shows it on the upper side of the wing, with the sections as dashed lines.
The shocks are at the correct position over most of the span.
Close to the root, the main shock is too far downstream, because the simulation neglects the boundary layer.
The lift coefficient is 0.283 and the drag coefficient is 0.016.
