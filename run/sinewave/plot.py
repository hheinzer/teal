import os.path
import subprocess

import matplotlib.pyplot as plt
import numpy as np
import pyvista as pv

CASES = ["euler", "navierstokes"]
CELLS = [10, 20, 40]
FIELDS = ["density", "velocity", "pressure"]


def ensure_solution(case, num):
    exe = f"bin/sinewave/{case}"
    fname = f"{exe}_{num}_00010.hdf"
    if not os.path.isfile(fname):
        subprocess.run(["mpirun", "-n", "6", exe, "-q", str(num)], check=True)
    return fname


def compute_error(fname):
    mesh = pv.read(fname)
    mesh = mesh.extract_cells(mesh["vtkGhostType"] == 0)

    def error(field):
        diff = mesh[field] - mesh[f"{field}-ref"]
        if diff.ndim == 2:
            diff = diff[:, 0]
        return np.sqrt(np.mean(diff**2))

    return [error(field) for field in FIELDS]


def main():
    subprocess.run(["make"], check=True)

    size = 2 / np.array(CELLS)
    _, axs = plt.subplots(ncols=2, sharey=True, figsize=(8, 4), layout="constrained")

    for ax, case in zip(axs, CASES):
        errors = [compute_error(ensure_solution(case, num)) for num in CELLS]
        for field, error in zip(FIELDS, zip(*errors)):
            ax.loglog(size, error, "o-", label=field)
        ax.loglog(size, 0.5 * size**2, "k--", label="second order")
        ax.set_xticks(size, [f"{s:g}" for s in size])
        ax.minorticks_off()
        ax.set_title(case)
        ax.set_xlabel("cell size")

    axs[0].set_ylabel("error")
    axs[0].legend()
    plt.savefig("run/sinewave/sinewave.svg")


if __name__ == "__main__":
    main()
