import matplotlib.pyplot as plt
import numpy as np
import pyvista as pv


def read_density(index):
    mesh = pv.read(f"bin/rayleigh_taylor_instability/run_{index:05d}.hdf")
    mesh = mesh.extract_cells(mesh["vtkGhostType"] == 0)
    center = mesh["center"][:, :2].round(8)
    density = mesh["density"][np.lexsort(center.T)].reshape(300, 100)
    return mesh.field_data["time"][0], density


def main():
    fig, axs = plt.subplots(
        ncols=5, figsize=(10, 5.4), sharey=True, layout="compressed"
    )

    for ax, index in zip(axs, [2, 4, 6, 8, 10]):
        time, density = read_density(index)
        extent = (-0.25, 0.25, -0.75, 0.75)
        image = ax.imshow(density, origin="lower", extent=extent, vmin=0.9, vmax=2.1)
        ax.set_title(f"time = {time:g}")
        ax.set_xlabel("x-axis")

    axs[0].set_ylabel("y-axis")
    fig.colorbar(image, ax=axs, label="density", pad=0.01)

    plt.savefig(
        "run/rayleigh_taylor_instability/rayleigh_taylor_instability.svg", dpi=200
    )


if __name__ == "__main__":
    main()
