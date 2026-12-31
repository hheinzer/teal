import matplotlib.pyplot as plt
import numpy as np
import pyvista as pv


def read_density(index):
    mesh = pv.read(f"bin/kelvin_helmholtz_instability/run_{index:05d}.hdf")
    mesh = mesh.extract_cells(mesh["vtkGhostType"] == 0)
    center = mesh["center"][:, :2].round(8)
    num = int(np.sqrt(mesh.n_cells))
    density = mesh["density"][np.lexsort(center.T)].reshape(num, num)
    return mesh.field_data["time"][0], density


def main():
    fig, axs = plt.subplots(ncols=4, figsize=(12, 3), sharey=True, layout="compressed")

    for ax, index in zip(axs, [2, 4, 6, 10]):
        time, density = read_density(index)
        image = ax.imshow(
            density, origin="lower", extent=(0, 1, 0, 1), vmin=0.9, vmax=2.1
        )
        ax.set_title(f"time = {time:.1f}")
        ax.set_xlabel("x-axis")

    axs[0].set_ylabel("y-axis")
    fig.colorbar(image, ax=axs, label="density", pad=0.01)

    plt.savefig(
        "run/kelvin_helmholtz_instability/kelvin_helmholtz_instability.svg", dpi=200
    )


if __name__ == "__main__":
    main()
