from glob import glob

import matplotlib.pyplot as plt
import numpy as np
import pyvista as pv


def main():
    fname = sorted(glob("bin/periodic_hill/run_?????.hdf"))[-1]
    mesh = pv.read(fname)
    mesh = mesh.extract_cells(mesh["vtkGhostType"] == 0)
    center = mesh["center"][:, :2].round(8)
    order = np.lexsort((center[:, 1], center[:, 0]))
    x, y = center[order].reshape(150, 50, 2).transpose(2, 0, 1)
    velocity = mesh["velocity"][order, 0].reshape(150, 50)
    height = y[:, 1:2] - y[:, 0:1]
    stream = np.cumsum(velocity * height, axis=1) - velocity * height / 2

    mesh = mesh.slice(normal="z").triangulate()
    faces = mesh.faces.reshape(-1, 4)[:, 1:]

    fig, ax = plt.subplots(figsize=(9, 3.4), layout="compressed")

    image = ax.tripcolor(
        mesh.points[:, 0],
        mesh.points[:, 1],
        faces,
        mesh["velocity"][:, 0],
        rasterized=True,
    )
    fig.colorbar(image, ax=ax, label="x-velocity", pad=0.01)

    levels = np.concatenate(([-0.045, -0.03, -0.015], np.arange(0, 2.8, 0.2)))
    ax.contour(x, y, stream, levels, colors="white", linewidths=0.8, linestyles="-")
    ax.set_aspect("equal")
    ax.set_xlim(0, 9)
    ax.set_ylim(0, 3)
    ax.set_xlabel("x-axis")
    ax.set_ylabel("y-axis")

    plt.savefig("run/periodic_hill/periodic_hill.svg", dpi=200)


if __name__ == "__main__":
    main()
