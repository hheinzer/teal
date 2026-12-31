from glob import glob

import matplotlib.pyplot as plt
import numpy as np
import pyvista as pv


def main():
    fname = sorted(glob("bin/forward_facing_step/run_?????.hdf"))[-1]
    mesh = pv.read(fname)
    mesh = mesh.extract_cells(mesh["vtkGhostType"] == 0)

    center = mesh["center"][:, :2].round(8)
    x, col = np.unique(center[:, 0], return_inverse=True)
    y, row = np.unique(center[:, 1], return_inverse=True)
    density = np.full((len(y), len(x)), np.nan)
    density[row, col] = mesh["density"]

    fig, ax = plt.subplots(nrows=2, figsize=(9, 8), layout="constrained")

    image = ax[0].imshow(density, origin="lower", extent=(0, 3, 0, 1))
    fig.colorbar(image, ax=ax[0], label="density", location="top", aspect=40)

    levels = np.linspace(np.nanmin(density), np.nanmax(density), 30)
    ax[1].contour(x, y, density, levels, colors="k", linewidths=0.5)
    ax[1].fill([0.6, 3, 3, 0.6], [0, 0, 0.2, 0.2], "lightgray")
    ax[1].set_aspect("equal")

    for a in ax:
        a.set_xlim(0, 3)
        a.set_ylim(0, 1)
        a.set_xlabel("x-axis")
        a.set_ylabel("y-axis")

    plt.savefig("run/forward_facing_step/forward_facing_step.svg", dpi=200)


if __name__ == "__main__":
    main()
