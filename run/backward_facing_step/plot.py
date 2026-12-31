from glob import glob

import matplotlib.pyplot as plt
import numpy as np
import pyvista as pv


def find_zeros(x, y):
    (i,) = np.nonzero(y[:-1] * y[1:] < 0)
    return x[i] - y[i] * (x[i + 1] - x[i]) / (y[i + 1] - y[i])


def main():
    fname = sorted(glob("bin/backward_facing_step/run_?????.hdf"))[-1]
    mesh = pv.read(fname)
    mesh = mesh.extract_cells(mesh["vtkGhostType"] == 0)
    center = mesh["center"][:, :2].round(8)
    order = np.lexsort(center.T)
    x, y = np.unique(center[:, 0]), np.unique(center[:, 1])
    velocity = mesh["velocity"][order, 0].reshape(len(y), len(x))
    stream = np.cumsum(velocity, axis=0) - velocity / 2
    stream /= np.sum(velocity, axis=0)

    print("lower wall:", find_zeros(x, velocity[0]))
    print("upper wall:", find_zeros(x, velocity[-1]))

    fig, ax = plt.subplots(figsize=(10, 2.8), layout="constrained")

    extent = (0, 60, 0, 2)
    image = ax.imshow(velocity, origin="lower", extent=extent, aspect="auto")
    fig.colorbar(image, ax=ax, label="x-velocity", pad=0.01)

    levels = [-0.06, -0.04, -0.02, 0, 0.1, 0.3, 0.5, 0.7, 0.9, 1, 1.005, 1.01]
    ax.contour(x, y, stream, levels, colors="white", linewidths=0.8, linestyles="-")
    ax.set_xlim(0, 30)
    ax.set_xlabel("x-axis")
    ax.set_ylabel("y-axis")

    plt.savefig("run/backward_facing_step/backward_facing_step.svg", dpi=200)


if __name__ == "__main__":
    main()
