from glob import glob

import h5py
import matplotlib.pyplot as plt
import numpy as np
import pyvista as pv
from scipy.optimize import brentq

GAMMA = 1.4
MACH = 3
ALPHA = np.radians(5)
THETA = np.arctan(0.2)


def oblique_shock(mach, theta):
    def deflection(beta):
        normal = (mach * np.sin(beta)) ** 2
        return np.arctan(
            2 / np.tan(beta) * (normal - 1) / (mach**2 * (GAMMA + np.cos(2 * beta)) + 2)
        )

    beta = brentq(lambda beta: deflection(beta) - theta, np.arcsin(1 / mach), 1)
    normal = (mach * np.sin(beta)) ** 2
    pressure = 1 + 2 * GAMMA / (GAMMA + 1) * (normal - 1)
    mach = np.sqrt(
        (1 + (GAMMA - 1) / 2 * normal) / (GAMMA * normal - (GAMMA - 1) / 2)
    ) / np.sin(beta - theta)
    return beta, pressure, mach


def expansion_fan(mach, theta):
    def angle(mach):
        ratio = (GAMMA + 1) / (GAMMA - 1)
        root = np.sqrt(mach**2 - 1)
        return np.sqrt(ratio) * np.arctan(root / np.sqrt(ratio)) - np.arctan(root)

    def pressure(mach):
        return (1 + (GAMMA - 1) / 2 * mach**2) ** (-GAMMA / (GAMMA - 1))

    mach2 = brentq(lambda mach2: angle(mach2) - angle(mach) - theta, mach, 100)
    return pressure(mach2) / pressure(mach)


def main():
    beta_upper, front, mach = oblique_shock(MACH, THETA - ALPHA)
    rear = front * expansion_fan(mach, 2 * THETA)
    beta_lower, lower, _ = oblique_shock(MACH, ALPHA)

    fig, ax = plt.subplots(ncols=2, figsize=(10, 4), layout="constrained")

    fname = sorted(glob("bin/supersonic_wedge/run_?????.hdf"))[-1]
    mesh = pv.read(fname)
    mesh = mesh.extract_cells(mesh["vtkGhostType"] == 0)
    mesh = mesh.slice(normal="z").triangulate()
    x, y = mesh.points[:, 0], mesh.points[:, 1]
    faces = mesh.faces.reshape(-1, 4)[:, 1:]
    image = ax[0].tripcolor(x, y, faces, mesh["pressure"], rasterized=True)
    fig.colorbar(image, ax=ax[0], label="pressure")

    for angle in [ALPHA + beta_upper, ALPHA - beta_lower]:
        ax[0].plot([-1, 4], [0, 5 * np.tan(angle)], "k--", lw=1)
    ax[0].fill([-1, 1, 0], [0, 0, 0.2], "w")
    ax[0].set_aspect("equal")
    ax[0].set_xlim(-2, 4)
    ax[0].set_ylim(-3, 3)
    ax[0].set_xlabel("x-axis")
    ax[0].set_ylabel("y-axis")

    with h5py.File("bin/supersonic_wedge/run_polar_5.h5", "r") as file:
        center = file["center"][...]
        pressure_c = file["pressure_c"][...]

    is_upper = center[:, 1] > 1e-6
    for mask, label in [
        (is_upper, "teal, upper side"),
        (~is_upper, "teal, lower side"),
    ]:
        order = np.argsort(center[mask, 0])
        ax[1].plot(center[mask, 0][order], pressure_c[mask][order], label=label)

    dynamic = GAMMA / 2 * MACH**2
    exact = (np.array([front, front, rear, rear, lower, lower]) - 1) / dynamic
    ax[1].plot([-1, 0, 0, 1], exact[:4], "k--", label="exact")
    ax[1].plot([-1, 1], exact[4:], "k--")
    ax[1].invert_yaxis()
    ax[1].set_xlabel("x-axis")
    ax[1].set_ylabel("pressure coefficient")
    ax[1].legend()

    plt.savefig("run/supersonic_wedge/supersonic_wedge.svg", dpi=200)


if __name__ == "__main__":
    main()
