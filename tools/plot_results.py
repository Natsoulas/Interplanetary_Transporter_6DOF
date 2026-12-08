#!/usr/bin/env python3
"""Plot the CSV logs written by sim6dof (the figures of
6DOF_RCS_Sim/control_performance_visualization.m).

usage: python3 tools/plot_results.py [output_dir] [--save]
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


def load(path):
    with open(path) as f:
        rows = list(csv.DictReader(f))
    return {k: np.array([float(r[k]) for r in rows]) for k in rows[0]}


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    out = args[0] if args else "output"
    tel = load(os.path.join(out, "telemetry.csv"))
    thr = load(os.path.join(out, "thrusters.csv"))
    t = tel["t"]

    def fig(title, ylabel, series, labels):
        plt.figure(figsize=(9, 4.5))
        for s, lab in zip(series, labels):
            plt.plot(t, s, label=lab, lw=1)
        plt.title(title)
        plt.xlabel("Time (s)")
        plt.ylabel(ylabel)
        plt.legend()
        plt.grid(alpha=0.3)
        plt.tight_layout()
        if SAVE:
            name = title.lower().replace(" ", "_").replace(".", "").replace("/", "_")
            plt.savefig(os.path.join(out, name + ".png"), dpi=120)

    xyz = ["x", "y", "z"]
    fig("Torque Command vs. Time", "Commanded torque (N m)", [tel[f"Lcmd{i}"] for i in (1, 2, 3)], xyz)
    fig("Applied Torque vs. Time", "Mean thruster torque (N m)", [tel[f"Lapp{i}"] for i in (1, 2, 3)], xyz)
    fig("Body to Inertial Quaternion", "Quaternion", [tel[f"q{i}"] for i in range(4)], ["q0", "q1", "q2", "q3"])
    fig("Angular Velocity vs. Time", "rad/s", [tel[f"w{i}"] for i in (1, 2, 3)], ["w1", "w2", "w3"])
    fig("Body to Reference Quaternion", "Quaternion", [tel[f"qbr{i}"] for i in range(4)], ["q0", "q1", "q2", "q3"])
    fig("Attitude Error", "Principal angle (deg)", [tel["att_err_deg"]], ["B relative to R"])
    fig("Position Tracking Error", "m", [tel[f"dr{i}"] for i in (1, 2, 3)], xyz)
    fig("Commanded Translational Force", "N (inertial)", [tel[f"Fcmd_N{i}"] for i in (1, 2, 3)], xyz)
    fig("Semimajor Axis vs. Time", "m", [tel["a"]], ["a"])
    fig("Eccentricity vs. Time", "-", [tel["e"]], ["e"])
    fig("Inclination vs. Time", "deg", [tel["inc_deg"]], ["i"])
    fig("Propellant Used", "kg", [tel["propellant_kg"]], ["propellant"])

    # Thruster activity: on-time per thruster per control period.
    on = np.array([thr[k] for k in thr if k.startswith("on_ms_")])
    plt.figure(figsize=(9, 5))
    plt.imshow(on, aspect="auto", origin="lower", cmap="Reds",
               extent=[thr["t"][0] - 1, thr["t"][-1], 0.5, on.shape[0] + 0.5])
    plt.colorbar(label="on-time per period (ms)")
    plt.xlabel("Time (s)")
    plt.ylabel("Thruster")
    plt.title("Thruster Activity")
    plt.tight_layout()
    if SAVE:
        plt.savefig(os.path.join(out, "thruster_activity.png"), dpi=120)

    ax = plt.figure(figsize=(7, 6)).add_subplot(projection="3d")
    ax.plot(tel["r_des1"], tel["r_des2"], tel["r_des3"], "g", label="Desired")
    ax.plot(tel["r_sc1"], tel["r_sc2"], tel["r_sc3"], "--r", label="Spacecraft")
    ax.set_title("Spacecraft and Desired Trajectories (Earth-centred)")
    ax.legend()
    if SAVE:
        plt.savefig(os.path.join(out, "trajectories.png"), dpi=120)
    else:
        plt.show()


if __name__ == "__main__":
    main()
