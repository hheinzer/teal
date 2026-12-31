import matplotlib.pyplot as plt
import numpy as np
import pyvista as pv


def read_density(index):
    mesh = pv.read(f"bin/richtmyer_meshkov_instability/run_{index:05d}.hdf")
    mesh = mesh.extract_cells(mesh["vtkGhostType"] == 0)
    center = mesh["center"][:, :2].round(8)
    density = mesh["density"][np.lexsort(center.T)].reshape(100, 400)
    return mesh.field_data["time"][0], density


def main():
    fig, axs = plt.subplots(
        nrows=3, ncols=2, figsize=(11, 5), sharex=True, sharey=True, layout="compressed"
    )

    for ax, index in zip(axs.flat, [1, 2, 3, 5, 7, 10]):
        time, density = read_density(index)
        extent = (0, 60, 0, 15)
        image = ax.imshow(density, origin="lower", extent=extent, vmin=0.1, vmax=1.3)
        ax.set_title(f"time = {time:g}")

    for ax in axs[-1]:
        ax.set_xlabel("x-axis")
    for ax in axs[:, 0]:
        ax.set_ylabel("y-axis")
    fig.colorbar(image, ax=axs, label="density", pad=0.01)

    plt.savefig(
        "run/richtmyer_meshkov_instability/richtmyer_meshkov_instability.svg", dpi=200
    )


if __name__ == "__main__":
    main()
