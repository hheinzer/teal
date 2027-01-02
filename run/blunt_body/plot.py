from glob import glob

import matplotlib.pyplot as plt
import numpy as np
import pyvista as pv

MACH, GAMMA = 10, 1.4


def read_mesh(flux):
    mesh = pv.read(sorted(glob(f"bin/blunt_body/run_{flux}_?????.hdf"))[-1])
    return mesh.extract_cells(mesh["vtkGhostType"] == 0)


def nose_values(mesh):
    x, y = mesh["center"][:, 0], mesh["center"][:, 1]
    radius, angle = np.hypot(x, y).round(8), np.abs(np.arctan2(y, -x))
    nose = angle < 1.01 * angle.min()
    radius, index = np.unique(radius[nose], return_inverse=True)
    pressure = np.bincount(index, mesh["pressure"][nose]) / np.bincount(index)

    (i,) = np.nonzero(pressure > pressure[0] / 2)
    i = i[-1]
    fraction = (pressure[i] - pressure[0] / 2) / (pressure[i] - pressure[i + 1])
    shock = radius[i] + fraction * (radius[i + 1] - radius[i])
    return pressure[0], shock - 1


def stagnation_pressure():
    density = (GAMMA + 1) * MACH**2 / ((GAMMA - 1) * MACH**2 + 2)
    pressure = 1 + 2 * GAMMA / (GAMMA + 1) * (MACH**2 - 1)
    mach2 = MACH**2 / (density * pressure)
    return pressure * (1 + (GAMMA - 1) / 2 * mach2) ** (GAMMA / (GAMMA - 1))


def main():
    fluxes = ["hlle", "roe"]
    meshes = [read_mesh(flux) for flux in fluxes]

    pressure, distance = nose_values(meshes[0])
    print(f"stagnation pressure: {pressure:.1f} (exact: {stagnation_pressure():.1f})")
    print(
        f"shock distance: {distance:.3f} (Billig: {0.386 * np.exp(4.67 / MACH**2):.3f})"
    )

    fig, axs = plt.subplots(ncols=2, figsize=(7, 6), sharey=True, layout="compressed")

    for ax, flux, mesh in zip(axs, fluxes, meshes):
        mesh = mesh.slice(normal="z").triangulate()
        image = ax.tripcolor(
            mesh.points[:, 0],
            mesh.points[:, 1],
            mesh.faces.reshape(-1, 4)[:, 1:],
            mesh["density"],
            vmin=1.4,
            vmax=max(mesh["density"].max() for mesh in meshes),
            rasterized=True,
        )
        ax.set_aspect("equal")
        ax.set_title(flux)
        ax.set_xlabel("x-axis")
    axs[0].set_ylabel("y-axis")
    fig.colorbar(image, ax=axs, label="density", pad=0.02)

    plt.savefig("run/blunt_body/blunt_body.svg", dpi=200)


if __name__ == "__main__":
    main()
