"""Surface hydrogen-bond analysis for the 11 classical compositions.

Uses the same four donor/acceptor selections as the earlier hb_*.xvg files:
  silica OH -> water O
  silica OH -> ethanol O
  water H  -> silica O
  ethanol H-> silica O
"""
from pathlib import Path
import subprocess, re
import numpy as np
import pandas as pd

REPO = Path("/Users/bhumika/25MP014-solvation-free-energy")
BASE = REPO / "simulations" / "silica" / "stageB_classical_TI"
SIX = REPO / "simulations" / "silica" / "stageB_six"
OUT = REPO / "results" / "preferential_solvation"
GMX = "/opt/homebrew/bin/gmx"
TEMPLATE = BASE / "mix_05_x0.5"

S = {
    0.0: (BASE / "mix_00_x0.0", "nvt"),
    0.1: (BASE / "mix_01_x0.1", "nvt"),
    0.2: (BASE / "mix_02_x0.2", "nvt"),
    0.3: (BASE / "mix_03_x0.3", "nvt10"),
    0.4: (SIX / "final_x0.4", "nvt10"),
    0.5: (BASE / "mix_05_x0.5", "nvt"),
    0.6: (SIX / "final_x0.6", "nvt10"),
    0.7: (BASE / "mix_07_x0.7", "nvt10"),
    0.8: (SIX / "final_x0.8", "nvt10"),
    0.9: (BASE / "mix_09_x0.9", "nvt10"),
    1.0: (SIX / "final_x1.0", "nvt10"),
}


def molecules(top):
    mol = {}
    inside = False
    for line in top.read_text().splitlines():
        if line.strip().startswith("[ molecules ]"):
            inside = True
            continue
        if inside and line.strip() and not line.strip().startswith(";"):
            p = line.split()
            if len(p) >= 2 and p[0] in ("SILICA", "ETH", "SOL"):
                mol[p[0]] = p[1]
    return mol


def run(cmd, cwd):
    p = subprocess.run(cmd, cwd=cwd, stdout=subprocess.DEVNULL,
                       stderr=subprocess.STDOUT)
    if p.returncode:
        raise RuntimeError(" ".join(cmd))


def read_num(path):
    rows = []
    for line in path.read_text().splitlines():
        if line.startswith(("#", "@")) or not line.strip():
            continue
        t = line.split()
        rows.append([float(t[0]), float(t[1])])
    a = np.asarray(rows)
    m = a[:, 0] >= 2.0
    return float(a[m, 1].mean()), float(a[m, 1].std() / np.sqrt(m.sum()))


rows = []
for x, (d, stem) in S.items():
    print(f"=== x={x:.1f} {d.name}", flush=True)
    for f in ("silica_hb.itp", "hb.mdp"):
        if not (d / f).exists():
            (d / f).write_bytes((TEMPLATE / f).read_bytes())
    mol = molecules(d / "topol.top")
    txt = f'''; H-bond analysis topology
#include "oplsaa.ff/forcefield.itp"
#include "silica_hb.itp"
#include "oplsaa.ff/spce.itp"
#include "oplsaa.ff/ethanol.itp"

[ system ]
ClayFF silica + water/ethanol x={x:.1f}

[ molecules ]
SILICA {mol.get('SILICA', '0')}
ETH {mol.get('ETH', '0')}
SOL {mol.get('SOL', '0')}
'''
    (d / "topol_hb.top").write_text(txt)
    run([GMX, "grompp", "-f", "hb.mdp", "-c", f"{stem}.gro", "-p", "topol_hb.top",
         "-o", "hb.tpr", "-maxwarn", "2"], d)

    specs = {
        "silOH_water": ("resname SIL and name OH HO", "resname SOL and name OW"),
        "silOH_etoh": ("resname SIL and name OH HO", "resname ETH and name OA"),
        "waterH_silO": ("resname SOL and name OW HW1 HW2", "resname SIL and name OB OH"),
        "etohH_silO": ("resname ETH and name OA HO", "resname SIL and name OB OH"),
    }
    vals = {}
    for tag, (r, t) in specs.items():
        out = f"ps_hb_{tag}.xvg"
        p = subprocess.run([GMX, "hbond", "-f", f"{stem}.xtc", "-s", "hb.tpr",
                            "-r", r, "-t", t, "-num", out],
                           cwd=d, stdout=subprocess.DEVNULL, stderr=subprocess.STDOUT)
        if p.returncode or not (d / out).exists():
            vals[tag] = (np.nan, np.nan)
        else:
            vals[tag] = read_num(d / out)
    rows.append({
        "x_etoh_bulk": x,
        "hb_silOH_water": vals["silOH_water"][0],
        "hb_silOH_water_err": vals["silOH_water"][1],
        "hb_silOH_etoh": vals["silOH_etoh"][0],
        "hb_silOH_etoh_err": vals["silOH_etoh"][1],
        "hb_waterH_silO": vals["waterH_silO"][0],
        "hb_waterH_silO_err": vals["waterH_silO"][1],
        "hb_etohH_silO": vals["etohH_silO"][0],
        "hb_etohH_silO_err": vals["etohH_silO"][1],
    })
    print("   ", rows[-1], flush=True)

df = pd.DataFrame(rows).sort_values("x_etoh_bulk")
df.to_csv(OUT / "surface_hbonds.csv", index=False)
print(df.round(2).to_string(index=False))
