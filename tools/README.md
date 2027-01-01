# Tools

Small scripts for debugging, profiling, and visualization.
Run them from the root directory of teal; `-h` shows all options of a script.

| script               | purpose                                                 | requires                                |
| -------------------- | ------------------------------------------------------- | --------------------------------------- |
| [`gdb`](gdb)         | run a program in the debugger                           | GDB, xterm (for multiple ranks)         |
| [`perf`](perf)       | profile a program                                       | perf, gprof2dot, Graphviz               |
| [`h5copy`](h5copy)   | copy an output file and its mesh into a single file     | HDF5 command line tools                 |
| [`pyvista`](pyvista) | render meshes and output files in a window or as images | Python with PyVista, mpi4py, darkdetect |
| [`ffmpeg`](ffmpeg)   | combine images into a video                             | FFmpeg                                  |

## Debugging

```bash
make DEBUG=1
tools/gdb -n 4 bin/riemann/sod
```

`DEBUG=1` turns on the assertions and the address and undefined behavior sanitizers.
Each rank opens in its own window and stops at the first error; with `-s`, only the first rank runs in the debugger.

## Profiling

```bash
make PROFILE=1
tools/perf -n 4 -f 2000 bin/explosion/2D
```

`PROFILE=1` keeps the information that perf needs to assign the time to the correct functions.
The text report and the call graph are written next to the program, here to `bin/explosion/2D_perf.out` and `bin/explosion/2D_perf.pdf`.
Short programs need more samples per second than the default of 200, which is set with `-f`.

## Visualization

Show the density of a single output file in a window:

```bash
tools/pyvista bin/supersonic_wedge/run_00001.hdf -s density
```

Save an image of every output file using 4 ranks and combine them into a video:

```bash
mpirun -n 4 tools/pyvista bin/supersonic_wedge/run_?????.hdf -s density
tools/ffmpeg -o density.mp4 bin/supersonic_wedge/run_*_density_*.png
```

Output files link to a separate mesh file, so both are needed to open them.
To share a single file, copy them into one:

```bash
tools/h5copy bin/supersonic_wedge/run_00001.hdf wedge.hdf
```
