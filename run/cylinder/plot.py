from glob import glob

import matplotlib.pyplot as plt
import numpy as np
import pyvista as pv


def read_mesh(fname):
    mesh = pv.read(fname)
    return mesh.extract_cells(mesh["vtkGhostType"] == 0)


def strouhal_number(fnames):
    time, velocity = [], []
    for fname in fnames:
        mesh = read_mesh(fname)
        cell = np.argmin(np.linalg.norm(mesh["center"][:, :2] - (2, 0), axis=1))
        time.append(mesh.field_data["time"][0])
        velocity.append(mesh["velocity"][cell, 1])
    time, velocity = np.array(time), np.array(velocity)

    (i,) = np.nonzero(velocity[:-1] * velocity[1:] < 0)
    slope = (velocity[i + 1] - velocity[i]) / (time[i + 1] - time[i])
    zeros = time[i] - velocity[i] / slope
    return (len(zeros) - 1) / (2 * (zeros[-1] - zeros[0]))


def main():
    fnames = sorted(glob("bin/cylinder/run_?????.hdf"))
    print(f"strouhal number: {strouhal_number(fnames[50:]):.3f}")

    mesh = read_mesh(fnames[-1]).cell_data_to_point_data()
    mesh = mesh.compute_derivative("velocity", gradient=False, vorticity=True)
    mesh = mesh.slice(normal="z").triangulate()
    faces = mesh.faces.reshape(-1, 4)[:, 1:]

    fig, ax = plt.subplots(figsize=(10, 3), layout="compressed")

    image = ax.tripcolor(
        mesh.points[:, 0],
        mesh.points[:, 1],
        faces,
        mesh["vorticity"][:, 2],
        cmap="RdBu_r",
        vmin=-3,
        vmax=3,
        shading="gouraud",
        rasterized=True,
    )
    fig.colorbar(image, ax=ax, label="vorticity", pad=0.01)
    ax.set_aspect("equal")
    ax.set_xlim(-2, 20)
    ax.set_ylim(-3, 3)
    ax.set_xlabel("x-axis")
    ax.set_ylabel("y-axis")

    plt.savefig("run/cylinder/cylinder.svg", dpi=200)


if __name__ == "__main__":
    main()
