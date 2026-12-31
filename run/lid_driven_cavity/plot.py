from glob import glob

import matplotlib.pyplot as plt
import numpy as np
import pyvista as pv
from scipy.interpolate import RegularGridInterpolator


def main():
    fname = sorted(glob("bin/lid_driven_cavity/run_?????.hdf"))[-1]
    mesh = pv.read(fname)
    mesh = mesh.extract_cells(mesh["vtkGhostType"] == 0)

    num = int(np.sqrt(mesh.n_cells))
    center = mesh["center"][:, :2].round(6)
    order = np.lexsort(center.T)
    x, y = center[order][:num, 0], center[order][::num, 1]
    velocity = mesh["velocity"][order].reshape(num, num, 3)[:, :, :2]
    sample = RegularGridInterpolator(
        (y, x), velocity, bounds_error=False, fill_value=None
    )

    fig, ax = plt.subplots(ncols=3, figsize=(12, 3.6), layout="constrained")

    speed = np.linalg.norm(velocity, axis=2)
    image = ax[0].pcolormesh(x, y, speed, shading="gouraud", rasterized=True)
    fig.colorbar(image, ax=ax[0], label="|velocity|")

    line = np.linspace(0, 1, 101)
    grid = np.stack(np.meshgrid(line, line, indexing="ij"), axis=2)
    u, v = np.moveaxis(sample(grid), 2, 0)
    ax[0].streamplot(line, line, u, v, color="w", linewidth=0.5, arrowsize=0.5)
    ax[0].set_aspect("equal")
    ax[0].set_xlim(0, 1)
    ax[0].set_ylim(0, 1)
    ax[0].set_xlabel("x-axis")
    ax[0].set_ylabel("y-axis")

    ghia_y, ghia_u = np.loadtxt("run/lid_driven_cavity/ghia_u.dat").T
    ax[1].plot(sample((y, 0.5))[:, 0], y, label="teal")
    ax[1].plot(ghia_u, ghia_y, "ko", ms=4, label="ghia")
    ax[1].set_xlabel("x-velocity")
    ax[1].set_ylabel("y-axis")
    ax[1].legend()

    ghia_x, ghia_v = np.loadtxt("run/lid_driven_cavity/ghia_v.dat").T
    ax[2].plot(x, sample((0.5, x))[:, 1], label="teal")
    ax[2].plot(ghia_x, ghia_v, "ko", ms=4, label="ghia")
    ax[2].set_xlabel("x-axis")
    ax[2].set_ylabel("y-velocity")
    ax[2].legend()

    plt.savefig("run/lid_driven_cavity/lid_driven_cavity.svg", dpi=200)


if __name__ == "__main__":
    main()
