from glob import glob

import matplotlib.pyplot as plt
import numpy as np
import pyvista as pv

MACH = 0.8395
SPAN = 1.47601797621980
TAPER = 0.562


def read_wing(fname):
    mesh = pv.read(fname)
    mesh = mesh.extract_cells(mesh["entity"] == 1)
    mesh["pressure_c"] = 2 * (mesh["pressure"] - 1 / (1.4 * MACH**2))
    return mesh


def plot_section(ax, wing, section, reference):
    z = section * SPAN
    line = wing.slice(normal="z", origin=(0, 0, z))
    x, y, _ = line.cell_centers().points.T
    x = (x - z * np.tan(np.radians(30))) / (1 - (1 - TAPER) * section)

    for mask, label in [(y > 0, "teal"), (y < 0, None)]:
        order = np.argsort(x[mask])
        ax.plot(x[mask][order], line["pressure_c"][mask][order], "C0", label=label)

    ax.plot(reference[:, 1], reference[:, 2], "ko", ms=3, label="experiment")
    ax.set_title(f"z/b = {section}")
    ax.set_xlabel("x/c")
    ax.set_ylim(1.1, -1.5)


def plot_surface(ax, wing, sections):
    upper = wing.extract_cells(wing.cell_centers().points[:, 1] > 0)
    x, _, z = upper.points.T
    faces = upper.cells.reshape(-1, 4)[:, 1:]
    image = ax.tripcolor(x, z, faces, upper["pressure_c"], rasterized=True)
    plt.colorbar(image, cax=ax.inset_axes((0.05, 0.35, 0.04, 0.6)))

    for section in sections:
        lead = section * SPAN * np.tan(np.radians(30))
        chord = 1 - (1 - TAPER) * section
        ax.plot([lead, lead + chord], [section * SPAN] * 2, "k--", lw=0.8)

    ax.set_aspect("equal", adjustable="datalim")
    ax.set_title("upper side")
    ax.set_axis_off()


def main():
    wing = read_wing(sorted(glob("bin/transonic_wing/run_?????.hdf"))[-1])
    data = np.loadtxt("run/transonic_wing/onera_m6.dat")

    fig, axs = plt.subplots(nrows=2, ncols=4, figsize=(12, 6), layout="constrained")

    sections = np.unique(data[:, 0])
    for ax, section in zip(axs.flat, sections):
        plot_section(ax, wing, section, data[data[:, 0] == section])

    plot_surface(axs[1, 3], wing, sections)

    axs[0, 0].legend()
    for ax in axs[:, 0]:
        ax.set_ylabel("pressure coefficient")

    plt.savefig("run/transonic_wing/transonic_wing.svg", dpi=200)


if __name__ == "__main__":
    main()
