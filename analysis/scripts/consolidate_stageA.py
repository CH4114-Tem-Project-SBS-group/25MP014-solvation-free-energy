"""Consolidate Stage-A results across all 11 conditions into one table.

Scans each condition's production log + trajectory, reuses the verified parser
from analyze_cond00.py, and writes:
  results/stageA_summary.csv
  results/stageA_summary.json

HONEST: `converged` here is a simple screen (temperature near 300 K AND
Si four-coordination >= 0.95). It is NOT a rigorous convergence proof.
Force field remains UNVALIDATED; no solvation free energy is computed.
"""
import csv
import importlib.util
import json
from pathlib import Path
import numpy as np

REPO = Path(__file__).resolve().parent
while not (REPO / "pyproject.toml").exists() and REPO != REPO.parent:
    REPO = REPO.parent

# load verified analysis helpers
spec = importlib.util.spec_from_file_location("ac", REPO / "analysis" / "scripts" / "analyze_cond00.py")
ac = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ac)

BASE = REPO / "simulations" / "silica" / "runs" / "conditions"
OUT = REPO / "results"

# condition dir -> (log file, dump file)
RUNS = {
    "cond00_purewater": ("stageA_longer.log", "stageA_longer.lammpstrj"),
    "cond01_EtOH1H2O9": ("cond01_longer.log", "cond01_longer.lammpstrj"),
}
for i in range(2, 11):
    names = {
        2: "cond02_EtOH2H2O8", 3: "cond03_EtOH3H2O7", 4: "cond04_EtOH4H2O6",
        5: "cond05_EtOH5H2O5", 6: "cond06_EtOH6H2O4", 7: "cond07_EtOH7H2O3",
        8: "cond08_EtOH8H2O2", 9: "cond09_EtOH9H2O1", 10: "cond10_pureEtOH",
    }
    n = names[i]
    base = REPO / "simulations" / "silica" / "runs" / "conditions" / n
    if n == "cond10_pureEtOH" and (base / "cond10_retry.log").exists():
        RUNS[n] = ("cond10_retry.log", "cond10_retry.lammpstrj")
    else:
        RUNS[n] = ("autoconv.log", f"{n}.lammpstrj")


def analyse(name, logf, dumpf):
    d = BASE / name
    log = d / logf
    dump = d / dumpf
    row = {"condition": name, "status": "missing", "wall_time": "", "errors": "",
           "temp_mean": "", "temp_block_std": "", "density_mean": "", "density_block_std": "",
           "si4": "", "si_o_mean": "", "o_h_mean": "", "converged_screen": False, "note": ""}
    if not log.exists():
        row["note"] = "no log"
        return row
    txt = log.read_text()
    row["errors"] = txt.count("ERROR")
    if "Total wall time:" in txt:
        row["wall_time"] = txt.split("Total wall time:")[-1].strip().splitlines()[0].strip()
        row["status"] = "completed"
    else:
        row["status"] = "running/incomplete"
    _, a = ac.thermo(txt)
    if len(a) and not np.isfinite(a).all():
        row["status"] = "invalid (NaN)"
        row["note"] = "non-finite thermo; trajectory unusable"
        for k in ("temp_mean", "temp_block_std", "density_mean", "density_block_std",
                  "si4", "si_o_mean", "o_h_mean"):
            row[k] = ""
        return row
    if len(a):
        m, s = ac.blocks(a[:, 1]); row["temp_mean"], row["temp_block_std"] = round(m, 2), round(s, 2)
        m, s = ac.blocks(a[:, 6]); row["density_mean"], row["density_block_std"] = round(m, 4), round(s, 4)
    if dump.exists():
        try:
            fr = ac.frames(dump)
            elem, pos, cell, origin = fr[-1]
            if not np.isfinite(pos).all():
                row["status"] = "invalid (NaN)"
                row["note"] = "non-finite positions in trajectory"
                for k in ("temp_mean", "temp_block_std", "density_mean", "density_block_std",
                          "si4", "si_o_mean", "o_h_mean"):
                    row[k] = ""
                return row
            Si = elem == "Si"; O = elem == "O"; H = elem == "H"
            siO = np.sqrt(((pos[Si][:, None, :] - pos[O][None, :, :]) ** 2).sum(-1))
            coord = (siO < 2.0).sum(1)
            oH = np.sqrt(((pos[O][:, None, :] - pos[H][None, :, :]) ** 2).sum(-1)).min(1)
            row["si4"] = round(float((coord == 4).mean()), 4)
            row["si_o_mean"] = round(float(siO.min(1).mean()), 3)
            row["o_h_mean"] = round(float(oH.mean()), 3)
        except Exception as e:
            row["note"] = f"dump parse error: {e}"
    if row["status"] != "completed":
        # do not report partial-run metrics as results
        for k in ("temp_mean", "temp_block_std", "density_mean", "density_block_std",
                  "si4", "si_o_mean", "o_h_mean"):
            row[k] = ""
        row["converged_screen"] = False
        row["note"] = "incomplete production run; metrics withheld"
        return row
    if row["temp_mean"] != "" and row["si4"] != "":
        row["converged_screen"] = bool(abs(row["temp_mean"] - 300) <= 25 and row["si4"] >= 0.95)
    if not row["converged_screen"] and not row["note"]:
        row["note"] = "fails simple convergence screen"
    return row


def main():
    rows = []
    for name, (lf, df) in RUNS.items():
        rows.append(analyse(name, lf, df))
    OUT.mkdir(exist_ok=True)
    cols = ["condition", "status", "wall_time", "errors", "temp_mean", "temp_block_std",
            "density_mean", "density_block_std", "si4", "si_o_mean", "o_h_mean",
            "converged_screen", "note"]
    with open(OUT / "stageA_summary.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols); w.writeheader(); w.writerows(rows)
    (OUT / "stageA_summary.json").write_text(json.dumps({
        "note": "Stage-A screen only; simple convergence test; FF unvalidated; no free energy",
        "conditions": rows}, indent=2))
    done = [r for r in rows if r["status"] == "completed"]
    print(f"wrote results/stageA_summary.csv/.json; completed={len(done)}/{len(rows)}")
    for r in rows:
        print(f"{r['condition']:22s} {r['status']:18s} err={r['errors']} "
              f"T={r['temp_mean']} d={r['density_mean']} Si4={r['si4']} conv={r['converged_screen']}")


if __name__ == "__main__":
    main()
