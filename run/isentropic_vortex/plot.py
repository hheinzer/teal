import os.path
import subprocess

import matplotlib.pyplot as plt
import numpy as np
import pyvista as pv

CELLS = [32, 64, 128]
FIELDS = ["density", "velocity", "pressure"]


def ensure_solution(num):
    exe = "bin/isentropic_vortex/run"
    fname = f"{exe}_{num}_00010.hdf"
    if not os.path.isfile(fname):
        subprocess.run(["mpirun", "-n", "6", exe, "-q", str(num)], check=True)
    return fname


def read_solution(fname):
    mesh = pv.read(fname)
    return mesh.extract_cells(mesh["vtkGhostType"] == 0)


def compute_error(mesh, field):
    diff = mesh[field] - mesh[f"{field}-ref"]
    if diff.ndim == 2:
        diff = diff[:, 0]
    return np.sqrt(np.mean(diff**2))


def main():
    subprocess.run(["make"], check=True)
    meshes = [read_solution(ensure_solution(num)) for num in CELLS]

    fig, ax = plt.subplots(ncols=2, figsize=(9, 4), layout="constrained")

    num, mesh = CELLS[-1], meshes[-1]
    order = np.lexsort(mesh["center"][:, :2].T)
    density = mesh["density"][order].reshape(num, num)
    image = ax[0].imshow(density, origin="lower", extent=(0, 10, 0, 10))
    ax[0].set_xlabel("x-axis")
    ax[0].set_ylabel("y-axis")
    fig.colorbar(image, ax=ax[0], label="density")

    size = 10 / np.array(CELLS)
    for field in FIELDS:
        error = [compute_error(mesh, field) for mesh in meshes]
        ax[1].loglog(size, error, "o-", label=field)
    ax[1].loglog(size, 0.1 * size**2, "k--", label="second order")
    ax[1].set_xticks(size, [f"{s:.2g}" for s in size])
    ax[1].minorticks_off()
    ax[1].set_xlabel("cell size")
    ax[1].set_ylabel("error")
    ax[1].legend()

    plt.savefig("run/isentropic_vortex/isentropic_vortex.svg")


if __name__ == "__main__":
    main()
