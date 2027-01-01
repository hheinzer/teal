# Tests

Small programs that check teal against exact solutions, known values, or conservation.
Run all of them from the root directory of teal:

```bash
make test
```

Every test runs on 8 MPI ranks and is reported as `passed` or `FAILED`.
The output of a test is written next to its program, for example to `bin/test/3_euler/time.out`.
The meshes of `read`, `periodic`, and `step` are generated with Gmsh on the first run.

To run a single test, build and start it like any other program:

```bash
make bin/test/3_euler/time
mpirun -n 4 bin/test/3_euler/time
```

`make DEBUG=1 test` turns on the assertions and the address and undefined behavior sanitizers, which find more errors but take longer.

A new `.c` file in one of the folders is added to `make test` automatically.
The macro `test` from [`test.h`](test.h) ends the program with an error if its condition is false.

## Core

| test                        | checks                                                                    |
| --------------------------- | ------------------------------------------------------------------------- |
| [`kdtree`](0_core/kdtree.c) | nearest points in a k-d tree, also if it is empty or has duplicate points |

## Mesh

All of these tests check the generated mesh with `mesh_validate`, for example that the faces of every cell form a closed surface.

| test                            | checks                                                                  |
| ------------------------------- | ----------------------------------------------------------------------- |
| [`create`](1_mesh/create.c)     | Cartesian mesh that is periodic, deformed, split, and written to a file |
| [`read`](1_mesh/read.c)         | same as `create`, but with a mesh from Gmsh                             |
| [`periodic`](1_mesh/periodic.c) | periodic sides with triangles and quadrilaterals                        |
| [`step`](1_mesh/step.c)         | domain with an inward corner                                            |
| [`warp`](1_mesh/warp.c)         | hexahedra with warped faces                                             |
| [`split`](1_mesh/split.c)       | cells are on the correct side after splitting the domain                |
| [`scale`](1_mesh/scale.c)       | very small mesh is valid and has correctly scaled gradient weights      |

## Equations

| test                                       | checks                                                              |
| ------------------------------------------ | ------------------------------------------------------------------- |
| [`create`](2_equations/create.c)           | user-defined equations can be created and written to a file         |
| [`average`](2_equations/average.c)         | averages over the two parts of a split domain                       |
| [`gradient`](2_equations/gradient.c)       | gradients are second-order accurate, and exact for linear functions |
| [`termination`](2_equations/termination.c) | names of termination conditions are matched to the correct variable |

## Euler

| test                                 | checks                                                                                               |
| ------------------------------------ | ---------------------------------------------------------------------------------------------------- |
| [`advance`](3_euler/advance.c)       | implicit Euler keeps a uniform flow on a deformed mesh                                               |
| [`boundary`](3_euler/boundary.c)     | slip walls conserve mass and energy, and the subsonic outflow keeps the outgoing wave                |
| [`convective`](3_euler/convective.c) | all flux functions are exact for equal states, and AUSMDV flux for two given states                  |
| [`floor`](3_euler/floor.c)           | negative pressures are corrected, NaN is kept, and the Riemann solver handles tiny pressures         |
| [`monitor`](3_euler/monitor.c)       | monitor function is called at the correct iterations                                                 |
| [`output`](3_euler/output.c)         | output files are written at the correct times                                                        |
| [`restart`](3_euler/restart.c)       | restart on a finer mesh keeps earlier output files intact, files with a partitioned mesh can be read |
| [`time`](3_euler/time.c)             | simulations end at the correct time, also for tiny times and after a restart                         |

## Navier-Stokes

| test                                    | checks                                                             |
| --------------------------------------- | ------------------------------------------------------------------ |
| [`boundary`](4_navierstokes/boundary.c) | no-slip walls conserve mass and energy                             |
| [`flux`](4_navierstokes/flux.c)         | fluxes through the boundaries balance the change inside the domain |

## Analysis

| test                          | checks                                                                                     |
| ----------------------------- | ------------------------------------------------------------------------------------------ |
| [`polar`](5_analysis/polar.c) | lift and drag in a vortex are second-order accurate, and friction in a shear flow is exact |
