from glob import glob

import matplotlib.pyplot as plt
import numpy as np


def main():
    fig, axs = plt.subplots(ncols=2, figsize=(10, 4), layout="constrained")

    for fname in sorted(glob("bin/taylor_green_vortex/run_*.dat")):
        num = int(fname.split("_")[-2])
        time, energy = np.loadtxt(fname, unpack=True)
        axs[0].plot(time, energy, label=f"teal, ${num}^3$ cells")
        axs[1].plot(time, -np.gradient(energy, time))

    fname = "run/taylor_green_vortex/flexi.dat"
    time, energy, dissipation = np.loadtxt(fname, unpack=True)
    axs[0].plot(time, energy, "k--", label="reference")
    axs[1].plot(time, dissipation, "k--")

    axs[0].set_ylabel("kinetic energy")
    axs[1].set_ylabel("dissipation rate")
    for ax in axs:
        ax.set_xlabel("time")
        ax.set_xlim(0, 10)
        ax.set_ylim(0, None)
    axs[0].legend()

    plt.savefig("run/taylor_green_vortex/taylor_green_vortex.svg")


if __name__ == "__main__":
    main()
