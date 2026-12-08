#!/usr/bin/env python3
"""Plot planet_orbits.csv (Earth, Moon and Mars orbits used by the simulation).

usage: python3 tools/plot_orbits.py [output_dir] [--save]
Requires numpy and matplotlib.
"""
import csv
import os
import sys

import matplotlib
import numpy as np

SAVE = "--save" in sys.argv
if SAVE:
    matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    out = args[0] if args else "output"
    with open(os.path.join(out, "planet_orbits.csv")) as f:
        rows = list(csv.DictReader(f))
    col = {k: np.array([float(r[k]) for r in rows]) for k in rows[0]}
    au = 1.495978707e11

    ax = plt.figure(figsize=(7, 7)).add_subplot(projection="3d")
    for body, c in (("moon", "tab:gray"), ("earth", "tab:blue"), ("mars", "tab:red")):
        ax.plot(col[body + "_x"] / au, col[body + "_y"] / au, col[body + "_z"] / au, color=c, lw=2, label=body.title())
    ax.scatter([0], [0], [0], color="orange", s=60, label="Sun")
    ax.set_xlabel("x (AU)")
    ax.set_ylabel("y (AU)")
    ax.set_zlabel("z (AU)")
    ax.set_title("Heliocentric ecliptic J2000 orbits")
    ax.legend()
    if SAVE:
        plt.savefig(os.path.join(out, "planet_orbits.png"), dpi=120)

    ax = plt.figure(figsize=(7, 7)).add_subplot(projection="3d")
    ax.plot(col["moon_geo_x"] / 1e3, col["moon_geo_y"] / 1e3, col["moon_geo_z"] / 1e3, color="tab:gray", lw=2)
    ax.scatter([0], [0], [0], color="tab:blue", s=60, label="Earth")
    ax.set_xlabel("x (km)")
    ax.set_ylabel("y (km)")
    ax.set_zlabel("z (km)")
    ax.set_title("Lunar orbit relative to the Earth")
    ax.legend()
    if SAVE:
        plt.savefig(os.path.join(out, "moon_orbit.png"), dpi=120)
    else:
        plt.show()


if __name__ == "__main__":
    main()
