#!/usr/bin/env python3
"""Plot the output of thruster_placement (the figures of thrusterplacement.m):
thruster layout on the cylinder, and torque / body-rate maps by azimuth and
elevation of the torque direction.

usage: python3 tools/plot_placement.py [placement_output] [--save]
Requires numpy and matplotlib.
"""
import csv
import os
import re
import sys

import matplotlib
import numpy as np

SAVE = "--save" in sys.argv
if SAVE:
    matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402


def read(path):
    with open(path) as f:
        lines = [ln for ln in f if not ln.startswith("#")]
    return list(csv.DictReader(lines))


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    out = args[0] if args else "placement_output"

    with open(os.path.join(out, "thrusters_body.csv")) as f:
        head = f.readline()
    m = re.search(r"radius = ([-\d.eE+]+), com = ([-\d.eE+]+),([-\d.eE+]+),([-\d.eE+]+)", head)
    R, com = (float(m.group(1)), np.array([float(m.group(i)) for i in (2, 3, 4)])) if m else (1.0, np.zeros(3))

    th = read(os.path.join(out, "thrusters_body.csv"))
    P = np.array([[float(t[k]) for k in ("x", "y", "z")] for t in th])
    D = np.array([[float(t[k]) for k in ("dir_x", "dir_y", "dir_z")] for t in th])
    F = np.array([float(t["force_N"]) for t in th])

    # Layout: cylinder of radius R (relative to the CG) with thrust arrows.
    ax = plt.figure(figsize=(7, 7)).add_subplot(projection="3d")
    zlo, zhi = P[:, 2].min() - 1.0, P[:, 2].max() + 1.0
    th_ang = np.linspace(0, 2 * np.pi, 60)
    zz = np.linspace(zlo, zhi, 2)
    TT, ZZ = np.meshgrid(th_ang, zz)
    ax.plot_surface(R * np.cos(TT) - com[0], R * np.sin(TT) - com[1], ZZ, alpha=0.15, color="tab:blue")
    scale = 0.25 * R * F / F.max()
    ax.quiver(P[:, 0], P[:, 1], P[:, 2], D[:, 0] * scale, D[:, 1] * scale, D[:, 2] * scale, color="r")
    ax.scatter(P[:, 0], P[:, 1], P[:, 2], color="r", s=12)
    ax.scatter([0], [0], [0], color="k", marker="x", s=40, label="CG")
    ax.set_xlabel("x (m)")
    ax.set_ylabel("y (m)")
    ax.set_zlabel("z (m)")
    ax.set_title("Thruster placement (body frame, origin at CG)")
    ax.legend()
    if SAVE:
        plt.savefig(os.path.join(out, "placement_layout.png"), dpi=120)

    env_path = os.path.join(out, "torque_envelope.csv")
    if not os.path.exists(env_path):
        if not SAVE:
            plt.show()
        return
    env = read(env_path)
    az = np.array([float(r["azimuth_deg"]) for r in env])
    el = np.array([float(r["elevation_deg"]) for r in env])

    def scatter(col, label, title, name):
        plt.figure(figsize=(9, 5))
        sc = plt.scatter(az, el, c=[float(r[col]) for r in env], s=40)
        plt.xlim(0, 360)
        plt.ylim(-90, 90)
        plt.xlabel("Azimuth (deg)")
        plt.ylabel("Elevation (deg)")
        plt.colorbar(sc, label=label)
        plt.title(title)
        plt.tight_layout()
        if SAVE:
            plt.savefig(os.path.join(out, name), dpi=120)

    scatter("torque_Nm", "Torque magnitude (N m)", "Torque scatterplot by Az & El", "torque_map.png")
    scatter("rate_10ms_deg_s", "Angular velocity magnitude (deg/s)",
            "Angular velocity by Az & El (10 ms burn)", "rate_10ms_map.png")
    scatter("rate_1s_deg_s", "Angular velocity magnitude (deg/s)",
            "Angular velocity by Az & El (1 s burn)", "rate_1s_map.png")
    if not SAVE:
        plt.show()


if __name__ == "__main__":
    main()
