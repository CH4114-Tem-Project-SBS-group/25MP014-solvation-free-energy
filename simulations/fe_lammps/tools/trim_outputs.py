#!/usr/bin/env python3
"""Drop output written at or after STEP so a resumed run appends without duplicates.

usage: python trim_outputs.py STEP      (run inside a composition directory)
  traj.lammpstrj : frames with timestep >= STEP are removed
  fep_wNN.dat    : data rows with step >= STEP are removed; files of windows that
                   start at or after STEP are deleted (they are recreated)
"""
import glob
import os
import sys

step = int(sys.argv[1])

# ---- trajectory
if os.path.exists("traj.lammpstrj"):
    with open("traj.lammpstrj", "rb") as fh:
        cut, pos = None, 0
        while True:
            line = fh.readline()
            if not line:
                break
            if line.startswith(b"ITEM: TIMESTEP"):
                frame_start = pos
                ts = int(fh.readline())
                if ts >= step:
                    cut = frame_start
                    break
            pos = fh.tell()
    if cut is not None:
        os.truncate("traj.lammpstrj", cut)
        print(f"traj.lammpstrj truncated at byte {cut} (first frame >= {step})")

# ---- fep files
for f in sorted(glob.glob("fep_w*.dat")):
    lines = open(f).read().splitlines(True)
    meta = [l.split() for l in lines if l.startswith("# w ")]
    if meta:
        m = meta[0]
        w, nw = int(m[m.index("w") + 1]), int(m[m.index("Nw") + 1])
        if w * nw >= step:
            os.remove(f)
            print(f"{f} removed (window starts at {w * nw} >= {step})")
            continue
    keep = [l for l in lines if l.startswith("#") or not l.strip() or int(float(l.split()[0])) < step]
    if len(keep) != len(lines):
        open(f, "w").writelines(keep)
        print(f"{f}: dropped {len(lines) - len(keep)} rows with step >= {step}")
