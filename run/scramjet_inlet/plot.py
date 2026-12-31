from glob import glob

import matplotlib.pyplot as plt
import numpy as np
import pyvista as pv


def main():
    fname = sorted(glob("bin/scramjet_inlet/run_?????.hdf"))[-1]
    mesh = pv.read(fname)
    mesh = mesh.extract_cells(mesh["vtkGhostType"] == 0)
    speed = np.linalg.norm(mesh["velocity"], axis=1)
    mesh["mach number"] = speed / np.sqrt(1.4 * mesh["pressure"] / mesh["density"])

    mesh = mesh.slice(normal="z").triangulate()
    x, y = mesh.points[:, 0], mesh.points[:, 1]
    faces = mesh.faces.reshape(-1, 4)[:, 1:]

    fig, axs = plt.subplots(
        nrows=2, figsize=(10, 4.6), sharex=True, layout="compressed"
    )

    for ax, field in zip(axs, ["pressure", "mach number"]):
        image = ax.tripcolor(x, y, faces, mesh[field], rasterized=True)
        fig.colorbar(image, ax=ax, label=field, pad=0.01)
        ax.set_aspect("equal")
        ax.set_xlim(0, 8)
        ax.set_ylim(0, 1.7)
        ax.set_ylabel("y-axis")
    axs[-1].set_xlabel("x-axis")

    plt.savefig("run/scramjet_inlet/scramjet_inlet.svg", dpi=200)


if __name__ == "__main__":
    main()
