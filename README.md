![teal](.logo.svg)

Teal is a C library for computational fluid dynamics.
It solves the compressible Euler and Navier-Stokes equations on 3D unstructured meshes using the finite-volume method.
Conservation laws, flux schemes, and boundary conditions are interchangeable and can easily be extended to new physics.

![sphere](.sphere.png)

## Highlights

**Meshes**

- 3D unstructured mixed meshes
- Cartesian mesh generator
- Parallel reader for Gmsh

**Parallelization**

- Automatic domain partitioning at startup
- Restart on a different mesh or number of MPI ranks

**Equations**

- Compressible Euler and Navier-Stokes
- User-defined source terms

**Accuracy**

- 2nd-order spatial accuracy
  - Least-squares gradient reconstruction
- Explicit and implicit time integration
  - Low-storage explicit Runge-Kutta schemes
  - Implicit Euler with Newton-GMRES solver

## Getting started

Clone and build:

```bash
git clone https://github.com/hheinzer/teal.git
cd teal
make
```

Executables are placed in the `bin` directory.
The best way to get started is by running one of the test cases in [run](run/), for example:

```bash
make run/supersonic_wedge/mesh.msh
mpirun -n 4 bin/supersonic_wedge/run
```

The first command is only needed for test cases that come with a `.geo` file.
The resulting VTKHDF files can be opened directly in ParaView.

## Requirements

- Clang or GCC (set `CC` in `Makefile`) plus `make`
- MPI implementation (Open MPI or MPICH) with `mpicc`
- Git and CMake (to download and build the dependencies)
- Gmsh 5 or newer (to generate meshes from `.geo` files)
- ParaView (to visualize the results)
- Python with NumPy, Matplotlib, and PyVista (for the plot scripts; some also need SciPy, h5py, or pypdf)

HDF5, METIS, and ParMETIS are downloaded and built automatically by the first `make`.

## Validation

Teal is compared with exact solutions, reference simulations, and measurements.
Each case links to its folder, where the README describes the setup and shows the plots.

| case                                                            | equations            | reference                        | result                                    |
| --------------------------------------------------------------- | -------------------- | -------------------------------- | ----------------------------------------- |
| [Sine wave](run/sinewave/)                                      | Euler, Navier-Stokes | manufactured solution            | second order                              |
| [Isentropic vortex](run/isentropic_vortex/)                     | Euler                | exact solution                   | second order                              |
| [Riemann problems](run/riemann/)                                | Euler                | exact solution                   | all waves at the correct position         |
| [Supersonic wedge](run/supersonic_wedge/)                       | Euler                | exact solution                   | lift and drag within 1%                   |
| [Scramjet inlet](run/scramjet_inlet/)                           | Euler                | exact solution                   | pressure and Mach number within 0.2%      |
| [Blunt body](run/blunt_body/)                                   | Euler                | exact solution, measurements     | pressure and shock distance within 2%     |
| [Rayleigh-Taylor instability](run/rayleigh_taylor_instability/) | Euler                | linear theory                    | growth rate within 1%                     |
| [Blasius boundary layer](run/blasius/)                          | Navier-Stokes        | solution of the Blasius equation | velocity within 1.3%                      |
| [Explosion](run/explosion/)                                     | Euler                | 1D simulation with teal          | 2D and 3D match 1D                        |
| [Lid-driven cavity](run/lid_driven_cavity/)                     | Navier-Stokes        | incompressible simulation        | velocity within 0.8% of the lid velocity  |
| [Backward-facing step](run/backward_facing_step/)               | Navier-Stokes        | incompressible simulations       | vortex lengths within the published range |
| [Cylinder](run/cylinder/)                                       | Navier-Stokes        | incompressible simulation        | Strouhal number within 1%                 |
| [Sphere](run/sphere/)                                           | Navier-Stokes        | simulation                       | drag within 6%                            |
| [Taylor-Green vortex](run/taylor_green_vortex/)                 | Navier-Stokes        | simulation with FLEXI            | energy within 0.7% of the initial energy  |
| [Airfoil](run/airfoil/)                                         | Euler                | XFOIL, measurements              | normal force within 6% of XFOIL           |
| [Transonic wing](run/transonic_wing/)                           | Euler                | measurements                     | shocks match except close to the root     |

## Performance

To assess the [strong scaling](https://hpc-wiki.info/hpc/Scaling) of teal, the [Taylor-Green vortex](run/taylor_green_vortex/) test case was run at three resolutions with varying numbers of MPI ranks for a fixed number of iterations.
Speedup and efficiency are computed relative to the 128-rank baseline.

| cells | iters | ranks | time      | speedup | efficiency [%] |
| ----- | ----- | ----- | --------- | ------- | -------------- |
| 128^3 | 45000 | 128   | 45m 19.4s | 1.00    | 100.0          |
| 128^3 | 45000 | 256   | 19m 36.3s | 2.31    | 115.6          |
| 128^3 | 45000 | 512   | 9m 31.4s  | 4.76    | 119.0          |
| 128^3 | 45000 | 1024  | 5m 15.2s  | 8.63    | 107.8          |
| 256^3 | 4500  | 128   | 43m 22.6s | 1.00    | 100.0          |
| 256^3 | 4500  | 256   | 21m 46.8s | 1.99    | 99.6           |
| 256^3 | 4500  | 512   | 10m 33.2s | 4.11    | 102.7          |
| 256^3 | 4500  | 1024  | 4m 45.4s  | 9.12    | 114.0          |
| 512^3 | 500   | 128   | 37m 58.0s | 1.00    | 100.0          |
| 512^3 | 500   | 256   | 18m 50.2s | 2.02    | 100.8          |
| 512^3 | 500   | 512   | 9m 42.3s  | 3.91    | 97.8           |
| 512^3 | 500   | 1024  | 4m 52.1s  | 7.80    | 97.5           |

## Contributing

Contributions are welcome!
If you find a bug or have a feature request, please open an issue.
To contribute code, open a pull request to the `next` branch.

## Acknowledgments

Teal is a successor to [ccfd](https://github.com/hheinzer/ccfd), which itself is a C rewrite of [cfdfv](https://github.com/flexi-framework/cfdfv).
While teal builds on the concepts of these projects, it does not share any code with them.

The development of teal has been guided by foundational literature in computational fluid dynamics.
Key resources include _Computational Fluid Dynamics: Principles and Applications_ by J. Blazek and _Riemann Solvers and Numerical Methods for Fluid Dynamics: A Practical Introduction_ by E. F. Toro.

## License

Teal is licensed under the GPL-3.0 [license](LICENSE).
