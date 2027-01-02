from glob import glob

import matplotlib.pyplot as plt
import numpy as np
import pyvista as pv


def main():
    fname = sorted(glob("bin/sphere/run_?????.hdf"))[-1]
    mesh = pv.read(fname)
    mesh = mesh.extract_cells(mesh["vtkGhostType"] == 0)
    mesh = mesh.cell_data_to_point_data().slice(normal="z").triangulate()
    mesh = mesh.compute_derivative("velocity", gradient=False, vorticity=True)
    faces = mesh.faces.reshape(-1, 4)[:, 1:]

    time, pressure, friction = np.loadtxt("bin/sphere/run_drag.dat", unpack=True)
    keep = time == np.minimum.accumulate(time[::-1])[::-1]
    time, pressure, friction = time[keep], pressure[keep], friction[keep]
    drag = pressure + friction
    for name, value in zip(
        ("total", "pressure", "friction"), (drag, pressure, friction)
    ):
        print(f"{name}: {np.mean(value[time > 50]):.3f}")

    fig, axs = plt.subplots(nrows=2, figsize=(10, 6), layout="constrained")

    image = axs[0].tripcolor(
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
    fig.colorbar(image, ax=axs[0], label="vorticity", pad=0.01)
    axs[0].set_aspect("equal")
    axs[0].set_xlim(-2, 20)
    axs[0].set_ylim(-3, 3)
    axs[0].set_xlabel("x-axis")
    axs[0].set_ylabel("y-axis")

    axs[1].plot(time, drag, label="teal")
    axs[1].axhline(0.475, color="k", linestyle="--", label="reference")
    axs[1].set_xlim(0, time[-1])
    axs[1].set_ylim(0.4, 0.7)
    axs[1].set_xlabel("time")
    axs[1].set_ylabel("drag coefficient")
    axs[1].legend()

    plt.savefig("run/sphere/sphere.svg", dpi=200)


if __name__ == "__main__":
    main()
