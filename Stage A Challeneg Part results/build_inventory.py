"""Read-only Stage-A file inventory and feasibility metadata.

This script only reads the existing Stage-A files.  It does not compute RDFs,
coordination numbers, hydrogen bonds or any trajectory observable.
"""
from pathlib import Path
import csv
import re
from collections import Counter

REPO = Path("/Users/bhumika/25MP014-solvation-free-energy")
BASE = REPO / "simulations" / "silica" / "runs" / "conditions"
OUT = REPO / "Stage A Challeneg Part results"
OUT.mkdir(parents=True, exist_ok=True)

MASS = {1: 28.0855, 2: 15.9994, 3: 1.008, 4: 12.011}
X = {0: 0.0, 1: 0.1, 2: 0.2, 3: 0.3, 4: 0.4, 5: 0.5,
     6: 0.6, 7: 0.7, 8: 0.8, 9: 0.9, 10: 1.0}

# Recommended production file set, determined from the input scripts.
PROD = {
    0: dict(dir="cond00_purewater", data="cond00_dense.data",
            traj="stageA_longer.lammpstrj", log="stageA_longer.log",
            inp="in.stageA_longer"),
    1: dict(dir="cond01_EtOH1H2O9", data="cond01_dense.data",
            traj="cond01_longer.lammpstrj", log="cond01_longer.log",
            inp="in.cond01_converge"),
    2: dict(dir="cond02_EtOH2H2O8", data="cond02_EtOH2H2O8.data",
            traj="cond02_EtOH2H2O8.lammpstrj", log="autoconv.log",
            inp="in.autoconv"),
    3: dict(dir="cond03_EtOH3H2O7", data="cond03_EtOH3H2O7.data",
            traj="cond03_EtOH3H2O7.lammpstrj", log="autoconv.log",
            inp="in.autoconv"),
    4: dict(dir="cond04_EtOH4H2O6", data="cond04_EtOH4H2O6.data",
            traj="cond04_EtOH4H2O6.lammpstrj", log="autoconv.log",
            inp="in.autoconv"),
    5: dict(dir="cond05_EtOH5H2O5", data="cond05_EtOH5H2O5.data",
            traj="cond05_EtOH5H2O5.lammpstrj", log="autoconv.log",
            inp="in.autoconv"),
    6: dict(dir="cond06_EtOH6H2O4", data="cond06_EtOH6H2O4.data",
            traj="cond06_EtOH6H2O4.lammpstrj", log="autoconv.log",
            inp="in.autoconv"),
    7: dict(dir="cond07_EtOH7H2O3", data="cond07_EtOH7H2O3.data",
            traj="cond07_EtOH7H2O3.lammpstrj", log="autoconv.log",
            inp="in.autoconv"),
    8: dict(dir="cond08_EtOH8H2O2", data="cond08_EtOH8H2O2.data",
            traj="cond08_EtOH8H2O2.lammpstrj", log="autoconv.log",
            inp="in.autoconv"),
    9: dict(dir="cond09_EtOH9H2O1", data="cond09_EtOH9H2O1.data",
            traj="cond09_EtOH9H2O1.lammpstrj", log="autoconv.log",
            inp="in.autoconv"),
    10: dict(dir="cond10_pureEtOH", data="cond10_pureEtOH.data",
             traj="cond10_retry.lammpstrj", log="cond10_retry.log",
             inp="in.retry"),
}


def read_summary():
    rows = {}
    p = REPO / "results" / "stageA_summary.csv"
    if not p.exists():
        return rows
    with p.open(newline="") as f:
        for r in csv.DictReader(f):
            rows[r["condition"]] = r
    return rows


def parse_data(path):
    L = path.read_text(errors="ignore").splitlines()
    nat = None
    for l in L[:20]:
        m = re.match(r"^\s*(\d+)\s+atoms\s*$", l)
        if m:
            nat = int(m.group(1))
            break
    box = []
    for l in L[:20]:
        p = l.split()
        if len(p) >= 4 and p[-2:] == ["xlo", "xhi"]:
            box.append(float(p[1]) - float(p[0]))
        if len(p) >= 4 and p[-2:] == ["ylo", "yhi"]:
            box.append(float(p[1]) - float(p[0]))
        if len(p) >= 4 and p[-2:] == ["zlo", "zhi"]:
            box.append(float(p[1]) - float(p[0]))
    ai = next(i for i, l in enumerate(L) if l.strip().startswith("Atoms"))
    typ, ids = [], []
    for l in L[ai + 1:]:
        p = l.split()
        if len(p) < 6 or not p[0].isdigit():
            continue
        ids.append(int(p[0]))
        typ.append(int(p[1]))
        if len(typ) >= nat:
            break
    c = Counter(typ)
    has_bonds = any(l.strip().startswith("Bonds") for l in L)
    has_vel = any(l.strip().startswith("Velocities") for l in L)
    return dict(natoms=nat, box=box, types=dict(c), ids=ids,
                has_bonds=has_bonds, has_velocities=has_vel,
                first264=dict(Counter(typ[:264])),
                np_ids_ok=(ids[:264] == list(range(1, 265))))


def parse_traj(path):
    L = path.read_text(errors="ignore").splitlines()
    frames = L.count("ITEM: TIMESTEP")
    ts = []
    nat = None
    box = None
    for i, l in enumerate(L):
        if l.startswith("ITEM: TIMESTEP") and i + 1 < len(L):
            ts.append(int(L[i + 1]))
        if l.startswith("ITEM: NUMBER OF ATOMS") and i + 1 < len(L):
            nat = int(L[i + 1])
        if l.startswith("ITEM: BOX BOUNDS") and box is None:
            b = [list(map(float, L[i + k].split())) for k in range(1, 4)]
            box = [b[j][1] - b[j][0] for j in range(3)]
    return dict(frames=frames, atoms=nat, timesteps=ts, box=box)


summary = read_summary()
file_rows = []
data_rows = []
traj_rows = []
rec_rows = []

for i in range(11):
    meta = PROD[i]
    d = BASE / meta["dir"]
    cond = d.name
    s = summary.get(cond, {})
    data = parse_data(d / meta["data"])
    traj = parse_traj(d / meta["traj"])
    n_eth = data["types"].get(4, 0) // 2
    n_water = data["types"].get(2, 0) - 146 - n_eth
    n_solvent = n_eth + n_water
    rec_rows.append(dict(
        condition=cond, x_ethanol=X[i],
        production_data=str((d / meta["data"]).relative_to(REPO)),
        production_trajectory=str((d / meta["traj"]).relative_to(REPO)),
        production_log=str((d / meta["log"]).relative_to(REPO)),
        production_input=str((d / meta["inp"]).relative_to(REPO)),
        frames=traj["frames"], atoms=traj["atoms"],
        box_x_A=round(traj["box"][0], 3) if traj["box"] else None,
        solvent_molecules=n_solvent, n_ethanol=n_eth, n_water=n_water,
        T_mean_K=s.get("temp_mean", ""), density_mean_g_cm3=s.get("density_mean", ""),
        si4_fraction=s.get("si4", ""), status=s.get("status", ""),
        note=s.get("note", ""),
    ))
    data_rows.append(dict(
        condition=cond, x_ethanol=X[i], file=meta["data"],
        atoms=data["natoms"], box_A="x".join(f"{v:.2f}" for v in data["box"]),
        Si=data["types"].get(1, 0), O=data["types"].get(2, 0),
        H=data["types"].get(3, 0), C=data["types"].get(4, 0),
        bonds=data["has_bonds"], velocities=data["has_velocities"],
        first264=str(data["first264"]), np_ids_1_264=data["np_ids_ok"],
        section="Atoms # charge (id type q x y z)"))

    # every file in the directory
    for f in sorted(d.iterdir()):
        if not f.is_file():
            continue
        name = f.name
        if name == meta["data"]:
            role = "production topology/coordinates"
        elif name == meta["traj"]:
            role = "production trajectory"
        elif name == meta["log"]:
            role = "production log"
        elif name == meta["inp"]:
            role = "production input"
        elif name.endswith(".final.data"):
            role = "smoke-test write_data output (10-step smoke run; not production)"
        elif name.endswith(".lammpstrj"):
            role = "alternative/smoke trajectory"
        elif name.endswith(".log"):
            role = "alternative/smoke log"
        elif name.startswith("in."):
            role = "alternative/smoke input"
        elif name == "ffield.reax":
            role = "ReaxFF force field"
        elif name.endswith(".data"):
            role = "alternative topology/coordinates"
        elif name.endswith(".stdout"):
            role = "run stdout"
        elif name == "run_smoke.sh":
            role = "smoke-test runner"
        else:
            role = "other"
        file_rows.append(dict(condition=cond, x_ethanol=X[i], filename=name,
                              size_bytes=f.stat().st_size, role=role,
                              production=(name in (meta["data"], meta["traj"],
                                                   meta["log"], meta["inp"]))))
    # all trajectories
    for f in sorted(d.glob("*.lammpstrj")):
        t = parse_traj(f)
        valid = True
        note = ""
        if cond == "cond10_pureEtOH" and f.name == "cond10_pureEtOH.lammpstrj":
            valid = False
            note = "autoconv.log ends with NaN; do not use"
        traj_rows.append(dict(
            condition=cond, x_ethanol=X[i], file=f.name, frames=t["frames"],
            atoms=t["atoms"], t_first=t["timesteps"][0] if t["timesteps"] else None,
            t_last=t["timesteps"][-1] if t["timesteps"] else None,
            box_A="x".join(f"{v:.2f}" for v in t["box"]) if t["box"] else "",
            production=(f.name == meta["traj"]), valid=valid, note=note))


def write_csv(name, rows, fields):
    with (OUT / name).open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)


write_csv("file_inventory.csv", file_rows,
          ["condition", "x_ethanol", "filename", "size_bytes", "role", "production"])
write_csv("data_inventory.csv", data_rows,
          ["condition", "x_ethanol", "file", "atoms", "box_A", "Si", "O", "H", "C",
           "bonds", "velocities", "first264", "np_ids_1_264", "section"])
write_csv("trajectory_inventory.csv", traj_rows,
          ["condition", "x_ethanol", "file", "frames", "atoms", "t_first", "t_last",
           "box_A", "production", "valid", "note"])
write_csv("recommended_stageA_files.csv", rec_rows,
          ["condition", "x_ethanol", "production_data", "production_trajectory",
           "production_log", "production_input", "frames", "atoms", "box_x_A",
           "solvent_molecules", "n_ethanol", "n_water", "T_mean_K",
           "density_mean_g_cm3", "si4_fraction", "status", "note"])

# Feasibility table
feas = [
    dict(analysis="A. Separate RDFs: Si(surface)-O(water), Si(surface)-O(ethanol)",
         feasibility="Conditional",
         reason="No OW/OA types, no molecule IDs, no bonds. Solvent O labels must be reconstructed from C-O connectivity; surface Si subset must be defined geometrically.",
         requirement="Static label build + per-frame integrity check; else report O-site RDFs."),
    dict(analysis="B. First RDF peaks and first minima; shell cutoffs",
         feasibility="Conditional / weak",
         reason="Only 10 frames over 0.5 ps (cond10: 20 frames) and low-density, high-temperature systems; RDFs will be noisy and the first minimum may be poorly defined.",
         requirement="Use all frames, wide bins, cutoff sensitivity 0.40-0.60 nm; do not over-interpret a single minimum."),
    dict(analysis="C. Water and ethanol O coordination around silica",
         feasibility="Conditional",
         reason="Possible after solvent O labels are reconstructed. Count each molecule once. Low density and short trajectories give large statistical uncertainty.",
         requirement="Molecule IDs from reconstructed labels; block averages; report frame-to-frame scatter."),
    dict(analysis="D. Preferential solvation: bulk x, shell x, Delta x",
         feasibility="Conditional",
         reason="Bulk composition is known exactly (100 solvent molecules). Shell composition requires intact molecule labels; the 34 A box with 100 molecules is not a bulk reservoir.",
         requirement="If labels fail, report oxygen-site fractions, not molecular mole fractions. State finite-size/density limitation."),
    dict(analysis="E. Hydrogen bonding: silica-water, silica-ethanol, water-ethanol",
         feasibility="Conditional",
         reason="Donors/acceptors can be assigned after labels, but there are no bond orders and only 0.5 ps; H-bond lifetimes are not meaningful.",
         requirement="Static/occupancy H-bond counts only; report per-frame averages and definitions."),
    dict(analysis="F. Block averages, uncertainties, cutoff sensitivity",
         feasibility="Limited",
         reason="10 frames (0.5 ps) for most systems; 20 frames for cond10. Only 2-4 blocks are possible; no independent replicates; systems are not equilibrated.",
         requirement="Report block and frame scatter; label as exploratory, not converged."),
]
write_csv("analysis_feasibility.csv", feas,
          ["analysis", "feasibility", "reason", "requirement"])

print("wrote inventory CSVs to", OUT)
print("conditions:", len(rec_rows), "files:", len(file_rows), "trajectories:", len(traj_rows))