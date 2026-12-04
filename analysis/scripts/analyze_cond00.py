"""Reproducible Stage-A analysis for cond00 from LAMMPS outputs.

Reads stageA_converge.log + stageA_converge.lammpstrj, emits:
  results/cond00_analysis.json   thermal + structure + convergence (block stats)
  results/cond00_rdf.csv         RDFs (Si-O, O-O, Si-H spurious, O-H) from last frames
  results/cond00_rdf.png         RDF figure
HONEST: results are NOT converged scientific results; force field NOT validated;
NO solvation free energy. Generated from actual LAMMPS output, nothing invented.
"""
from pathlib import Path
import json
import numpy as np

REPO = Path(__file__).resolve().parent
while not (REPO / "pyproject.toml").exists() and REPO != REPO.parent:
    REPO = REPO.parent
D = REPO / "simulations" / "silica" / "runs" / "conditions" / "cond00_purewater"
OUT = REPO / "results"
LOG = D / "stageA_converge.log"
DUMP = D / "stageA_converge.lammpstrj"


def _override():
    """Allow pointing at a different run: python analyze_cond00.py <log> <dump> <tag>."""
    import sys
    if len(sys.argv) >= 3:
        global LOG, DUMP, OUT_TAG
        LOG = Path(sys.argv[1]); DUMP = Path(sys.argv[2])
        OUT_TAG = sys.argv[3] if len(sys.argv) > 3 else Path(sys.argv[1]).stem
    else:
        OUT_TAG = "cond00"


OUT_TAG = "cond00"


def thermo(log):
    names = ["step", "temp", "press", "pe", "ke", "etotal", "density", "vol"]
    rows = []
    for line in log.splitlines():
        t = line.split()
        if len(t) == 8 and t[0].lstrip("-").isdigit():
            try:
                rows.append([float(x) for x in t])
            except ValueError:
                pass
    return names, np.array(rows, float)


def blocks(x, n=4):
    x = np.asarray(x, float); k = len(x) // n
    if k < 1:
        return float(x.mean()), 0.0
    m = [x[i * k:(i + 1) * k].mean() for i in range(n)]
    return float(np.mean(m)), float(np.std(m))


def frames(dump_path):
    txt = dump_path.read_text()
    out = []
    for fr in txt.split("ITEM: TIMESTEP"):
        if not fr.strip():
            continue
        L = fr.strip().splitlines()
        nat = int(L[L.index("ITEM: NUMBER OF ATOMS") + 1])
        hi = next(i for i, l in enumerate(L) if l.startswith("ITEM: ATOMS"))
        cols = L[hi].split()[2:]
        rows = [l.split() for l in L[hi + 1:hi + 1 + nat]]
        def num(n):
            i = cols.index(n); return np.array([float(r[i]) for r in rows])
        elem = np.array([r[cols.index("element")] for r in rows]) if "element" in cols else np.array(["?"] * nat)
        pos = np.stack([num("x"), num("y"), num("z")], 1)
        bounds = [list(map(float, L[L.index("ITEM: BOX BOUNDS pp pp pp") + k].split())) for k in range(1, 4)]
        cell = np.array([bounds[0][1] - bounds[0][0], bounds[1][1] - bounds[1][0], bounds[2][1] - bounds[2][0]])
        origin = np.array([bounds[0][0], bounds[1][0], bounds[2][0]])
        out.append((elem, pos, cell, origin))
    return out


def rdf(pos_i, pos_j, cell, rmax=8.0, nb=100, same=False):
    d = (pos_i[:, None, :] - pos_j[None, :, :]).copy()
    d -= np.round(d / cell) * cell          # minimum image
    dist = np.sqrt((d ** 2).sum(-1)).ravel()
    if same:
        dist = dist[dist > 1e-6]
    hist, edges = np.histogram(dist, bins=nb, range=(0.0, rmax))
    r = 0.5 * (edges[:-1] + edges[1:]); dr = edges[1] - edges[0]
    V = np.prod(cell); ni = len(pos_i); nj = len(pos_j)
    norm = ni * nj / V * 4 * np.pi * r ** 2 * dr
    norm = np.where(norm > 0, norm, 1.0)
    if same:
        norm = norm / 2.0
    return r, hist / norm


def main():
    _override()
    names, a = thermo(LOG.read_text())
    wall = LOG.read_text().split("Total wall time:")[-1].strip().splitlines()[0].strip() if "Total wall time:" in LOG.read_text() else None

    fr = frames(DUMP)
    # structure on last frame
    elem, pos, cell, origin = fr[-1]
    Si = elem == "Si"; O = elem == "O"; H = elem == "H"
    siO = np.sqrt(((pos[Si][:, None, :] - pos[O][None, :, :]) ** 2).sum(-1))
    coord = (siO < 2.0).sum(1)
    oH = np.sqrt(((pos[O][:, None, :] - pos[H][None, :, :]) ** 2).sum(-1)).min(1)
    siH = np.sqrt(((pos[Si][:, None, :] - pos[H][None, :, :]) ** 2).sum(-1)).min(1)

    # RDF averaged over last 3 frames
    acc = {}
    keys = [("Si-O", Si, O, False), ("O-O", O, O, True), ("O-H", O, H, False), ("Si-H", Si, H, False)]
    for k, _, _, _ in keys:
        acc[k] = []
    last_frames = fr[-3:] if len(fr) >= 3 else fr
    for elem, pos, cell, origin in last_frames:
        Si = elem == "Si"; O = elem == "O"; H = elem == "H"
        masks = {"Si-O": (Si, O, False), "O-O": (O, O, True), "O-H": (O, H, False), "Si-H": (Si, H, False)}
        for k, (mi, mj, same) in masks.items():
            r, g = rdf(pos[mi], pos[mj], cell, same=same)
            acc[k].append(g)
    rvals = r
    rdf_out = {k: np.mean(v, axis=0) for k, v in acc.items()}

    import csv
    with open(OUT / f"{OUT_TAG}_rdf.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["r_A", "g_SiO", "g_OO", "g_OH", "g_SiH"])
        for i in range(len(rvals)):
            w.writerow([round(float(rvals[i]), 4), round(float(rdf_out["Si-O"][i]), 5),
                        round(float(rdf_out["O-O"][i]), 5), round(float(rdf_out["O-H"][i]), 5),
                        round(float(rdf_out["Si-H"][i]), 5)])

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        plt.figure(figsize=(8, 5))
        for k in ["Si-O", "O-O", "O-H"]:
            plt.plot(rvals, rdf_out[k], label=k)
        plt.xlabel("r (A)"); plt.ylabel("g(r)"); plt.legend(); plt.title("cond00 RDF (not converged / unvalidated)")
        plt.savefig(OUT / f"{OUT_TAG}_rdf.png", dpi=120, bbox_inches="tight")
    except Exception as e:
        print("plot skipped:", e)

    # convergence block stats over available thermo (mixed NPT+NVT; not converged)
    conv = {}
    if len(a):
        for j, nm in enumerate(names[1:], 1):
            m, s = blocks(a[:, j]); conv[nm] = {"mean": round(m, 4), "block_std": round(s, 4)}

    result = {
        "condition": "cond00_purewater", "n_thermo_rows": int(len(a)), "wall_time": wall,
        "converged": False, "force_field_validated": False, "solvation_free_energy": None,
        "note": "Stage-A cond00 only; NOT converged; FF NOT validated; NO free energy.",
        "structure": {"natoms": int(len(elem)), "Si": int(Si.sum()), "O": int(O.sum()), "H": int(H.sum()),
                      "Si_O_nearest_A_mean": round(float(siO.min(1).mean()), 4),
                      "Si_four_coordination_fraction": round(float((coord == 4).mean()), 4),
                      "O_H_nearest_A_mean": round(float(oH.mean()), 4),
                      "Si_H_min_spurious": round(float(siH.min()), 4)},
        "convergence_block_stats": conv,
    }
    (OUT / f"{OUT_TAG}_analysis.json").write_text(json.dumps(result, indent=2))
    print(f"wrote results/{OUT_TAG}_analysis.json, {OUT_TAG}_rdf.csv, {OUT_TAG}_rdf.png")


if __name__ == "__main__":
    main()
