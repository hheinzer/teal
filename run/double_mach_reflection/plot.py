from glob import glob

import matplotlib.pyplot as plt
import numpy as np
import pyvista as pv


def main():
    fname = sorted(glob("bin/double_mach_reflection/run_?????.hdf"))[-1]
    mesh = pv.read(fname)
    mesh = mesh.extract_cells(mesh["vtkGhostType"] == 0)

    center = mesh["center"][:, :2].round(8)
    x, y = np.unique(center[:, 0]), np.unique(center[:, 1])
    density = mesh["density"][np.lexsort(center.T)].reshape(len(y), len(x))

    fig, ax = plt.subplots(nrows=2, figsize=(9, 8), layout="constrained")

    extent = (0, 3.25, 0, 1)
    image = ax[0].imshow(density, origin="lower", extent=extent)
    fig.colorbar(image, ax=ax[0], label="density", location="top", aspect=40)

    levels = np.linspace(1.731, 20.92, 30)
    ax[1].contour(x, y, density, levels, colors="k", linewidths=0.5)
    ax[1].set_aspect("equal")

    for a in ax:
        a.set_xlim(0, 3)
        a.set_ylim(0, 1)
        a.set_xlabel("x-axis")
        a.set_ylabel("y-axis")

    plt.savefig("run/double_mach_reflection/double_mach_reflection.svg", dpi=200)


if __name__ == "__main__":
    main()
