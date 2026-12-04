"""README-aligned order parameters per condition: coordination numbers.

Computes first-shell coordination numbers from the final frames:
  Si-O (silica framework, cutoff 2.0 A)
  Si-Si (framework, cutoff 3.5 A)
  O-O  (cutoff 3.5 A)
  O-H  (hydrogen bonding / hydroxyl, cutoff 2.5 A)
Averaged over the last 3 frames. Writes results/order_parameters.csv/.json.

HONEST: structural analysis only; NOT free energy; force field UNVALIDATED.
"""
import csv
import importlib.util
import json
from pathlib import Path
import numpy as np

REPO = Path(__file__).resolve().parent
while not (REPO / "pyproject.toml").exists() and REPO != REPO.parent:
    REPO = REPO.parent

spec = importlib.util.spec_from_file_location("ac", REPO / "analysis" / "scripts" / "analyze_cond00.py")
ac = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ac)

BASE = REPO / "simulations" / "silica" / "runs" / "conditions"
OUT = REPO / "results"

# condition -> (production log, trajectory); analysis only when log shows completion
RUNS = {
    "cond00_purewater": ("stageA_longer.log", "stageA_longer.lammpstrj"),
    "cond01_EtOH1H2O9": ("cond01_longer.log", "cond01_longer.lammpstrj"),
}
for i in range(2, 11):
    n = {2: "cond02_EtOH2H2O8", 3: "cond03_EtOH3H2O7", 4: "cond04_EtOH4H2O6",
         5: "cond05_EtOH5H2O5", 6: "cond06_EtOH6H2O4", 7: "cond07_EtOH7H2O3",
         8: "cond08_EtOH8H2O2", 9: "cond09_EtOH9H2O1", 10: "cond10_pureEtOH"}[i]
    base = REPO / "simulations" / "silica" / "runs" / "conditions" / n
    if n == "cond10_pureEtOH" and (base / "cond10_retry.log").exists():
        RUNS[n] = ("cond10_retry.log", "cond10_retry.lammpstrj")
    else:
        RUNS[n] = ("autoconv.log", f"{n}.lammpstrj")


def coordination(pos, cell, mask_i, mask_j, cutoff, same=False):
    """Mean number of j-neighbours within cutoff for atoms of set i (minimum image)."""
    if mask_i.sum() == 0 or mask_j.sum() == 0:
        return float("nan")
    pi, pj = pos[mask_i], pos[mask_j]
    d = pi[:, None, :] - pj[None, :, :]
    d -= np.round(d / cell) * cell
    dist = np.sqrt((d ** 2).sum(-1))
    counts = (dist < cutoff).sum(1)
    if same:
        counts = counts - 1  # exclude self
    return float(counts.mean())


def main():
    rows = []
    for name, (logname, dumpname) in RUNS.items():
        d = BASE / name
        log = d / logname
        dump = d / dumpname
        row = {"condition": name, "status": "missing", "si_o_cn": "", "si_si_cn": "",
               "oo_cn": "", "oh_cn": "", "frames_used": 0, "note": ""}
        completed = log.exists() and "Total wall time:" in log.read_text()
        if completed and "nan" in log.read_text().lower():
            row["status"] = "invalid (NaN)"; row["note"] = "non-finite thermo"
            rows.append(row); continue
        if not completed:
            row["status"] = "running/incomplete"
            row["note"] = "production log not complete; smoke dumps ignored"
            rows.append(row); continue
        if not dump.exists():
            row["note"] = "production log complete but no trajectory"
            rows.append(row); continue
        try:
            fr = ac.frames(dump)
            use = fr[-3:] if len(fr) >= 3 else fr
            if any(not np.isfinite(pos).all() for _, pos, _, _ in use):
                row["status"] = "invalid (NaN)"; row["note"] = "non-finite positions"
                rows.append(row); continue
            agg = {k: [] for k in ("si_o", "si_si", "oo", "oh")}
            for elem, pos, cell, origin in use:
                Si = elem == "Si"; O = elem == "O"; H = elem == "H"
                agg["si_o"].append(coordination(pos, cell, Si, O, 2.0))
                agg["si_si"].append(coordination(pos, cell, Si, Si, 3.5, same=True))
                agg["oo"].append(coordination(pos, cell, O, O, 3.5, same=True))
                agg["oh"].append(coordination(pos, cell, O, H, 2.5))
            row["si_o_cn"] = round(float(np.nanmean(agg["si_o"])), 3)
            row["si_si_cn"] = round(float(np.nanmean(agg["si_si"])), 3)
            row["oo_cn"] = round(float(np.nanmean(agg["oo"])), 3)
            row["oh_cn"] = round(float(np.nanmean(agg["oh"])), 3)
            row["frames_used"] = len(use)
            row["status"] = "ok"
        except Exception as e:
            row["note"] = f"error: {e}"
        rows.append(row)

    OUT.mkdir(exist_ok=True)
    cols = ["condition", "status", "si_o_cn", "si_si_cn", "oo_cn", "oh_cn", "frames_used", "note"]
    with open(OUT / "order_parameters.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols); w.writeheader(); w.writerows(rows)
    (OUT / "order_parameters.json").write_text(json.dumps(
        {"note": "structural order parameters (coordination numbers); NOT free energy; FF unvalidated",
         "conditions": rows}, indent=2))
    for r in rows:
        print(f"{r['condition']:22s} {r['status']:8s} Si-O={r['si_o_cn']} "
              f"Si-Si={r['si_si_cn']} O-O={r['oo_cn']} O-H={r['oh_cn']}")
    print("wrote results/order_parameters.csv/.json")


if __name__ == "__main__":
    main()
