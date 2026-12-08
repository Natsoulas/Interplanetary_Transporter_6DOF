#!/usr/bin/env python3
"""Convert the MATLAB thruster tables in 6DOF_RCS_Sim/ to the CSV layouts the
C++ code reads (see ThrusterTableFormat in include/sim6dof/model.hpp).

The MATLAB folder is no longer in the tree; restore it first with
    git checkout 66f2e41 -- 6DOF_RCS_Sim

usage: python3 tools/convert_mat_tables.py [matlab_dir] [data_dir]
Requires scipy, plus mat-io (pip install mat-io) for thruster_plac_data.mat,
which stores a MATLAB `string` array that scipy cannot decode.
"""
import csv
import os
import sys

import numpy as np
import scipy.io as sio

RING_HEADER = "label,number,azimuth_deg,height_m,dir_x,dir_y,dir_z,force_N"
BODY_HEADER = "id,x_m,y_m,z_m,dir_x,dir_y,dir_z,force_N"


def num(x):
    x = float(x)
    return "0" if x == 0 else "%.10g" % x


def write(path, fmt, notes, header, rows):
    with open(path, "w") as f:
        f.write("# format: %s\n" % fmt)
        for n in notes:
            f.write("# %s\n" % n)
        f.write(header + "\n")
        for r in rows:
            f.write(",".join(r) + "\n")
    print("wrote %s (%d thrusters)" % (path, len(rows)))


def main():
    src = sys.argv[1] if len(sys.argv) > 1 else "6DOF_RCS_Sim"
    dst = sys.argv[2] if len(sys.argv) > 2 else "data"
    os.makedirs(dst, exist_ok=True)

    m = sio.loadmat(os.path.join(src, "sc_thrusterdatagood.mat"))["MTAS_thrusterdata"]
    write(os.path.join(dst, "sc_thrusterdatagood.csv"), "ring",
          ["From sc_thrusterdatagood.mat (MTAS_thrusterdata): the default vehicle.",
           "Use with thruster_radius = 4, cg = 0,0,5.5."],
          RING_HEADER, [[num(r[0])] + [num(x) for x in r[1:]] for r in m])

    ic = sio.loadmat(os.path.join(src, "thrusterdatanew.mat"))["IC"][0, 0]
    td = ic["thrusterdata"]
    moi = np.diag(ic["MOI"])
    write(os.path.join(dst, "thrusterdatanew.csv"), "ring",
          ["From thrusterdatanew.mat (IC.thrusterdata).",
           "Use with thruster_radius = %s, inertia_diag = %s." % (num(ic["R"][0, 0]), ", ".join(num(x) for x in moi))],
          RING_HEADER, [[num(r[0])] + [num(x) for x in r[1:]] for r in td])

    t4s = sio.loadmat(os.path.join(src, "double_thruster4simplex.mat"))["thrusterin4simplex"]
    write(os.path.join(dst, "double_thruster4simplex.csv"), "body_cg",
          ["From double_thruster4simplex.mat (thrusterin4simplex): positions already relative to the CG.",
           "Same 48 thrusters as thrusterdatanew.csv with R = 1 and CG = (1.25, 0.1, 0)."],
          BODY_HEADER, [[num(x) for x in r] for r in t4s])

    with open(os.path.join(src, "T_table.csv"), encoding="utf-8-sig") as f:
        rows = [r for r in csv.reader(f) if r][1:]
    write(os.path.join(dst, "T_table.csv"), "body",
          ["From T_table.csv: the sample table of simplexrunner.m (unit forces).",
           "Positions are measured from the vehicle origin; the CG is subtracted on load."],
          BODY_HEADER, [[num(x) for x in r] for r in rows])

    try:
        from matio import load_from_mat
    except ImportError:
        print("mat-io not installed: skipping thruster_plac_data.mat")
        return
    tp = np.asarray(load_from_mat(os.path.join(src, "thruster_plac_data.mat"))["Thruster_PlacementData"])
    write(os.path.join(dst, "thruster_plac_data.csv"), "ring",
          ["From thruster_plac_data.mat (thrusterplacement.m output, MATLAB string array).",
           "Three 16-thruster rings at heights 2, 4, 6 m; use with thruster_radius = 1."],
          RING_HEADER, [[str(r[0])] + [num(x) for x in r[1:]] for r in tp])


if __name__ == "__main__":
    main()
