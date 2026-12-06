"""Stage A full challenge analysis: oxygen-site RDF, coordination, enrichment, H-bonds.

Reads only the recommended Stage-A production data/trajectory files.
Molecular identities were already shown to be unreliable; therefore every
solvent-O result is labelled as an OXYGEN-SITE result by INITIAL O PARENT.
No molecular mole fraction is claimed.

No Stage-B data are used. No simulation is run.
"""
from pathlib import Path
import csv
import json
import math
import shutil
from collections import defaultdict

import numpy as np
from scipy.signal import savgol_filter
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

REPO = Path("/Users/bhumika/25MP014-solvation-free-energy")
BASE = REPO / "simulations" / "silica" / "runs" / "conditions"
INTEG = REPO / "Stage A Challeneg Part results" / "01_molecule_integrity"
OUT = REPO / "Stage A Challeneg Part results" / "02_challenge_analysis"
OUT.mkdir(parents=True, exist_ok=True)
(OUT / "rdf_data").mkdir(exist_ok=True)

PROD = {
    0: dict(dir="cond00_purewater", data="cond00_dense.data",
            traj="stageA_longer.lammpstrj"),
    1: dict(dir="cond01_EtOH1H2O9", data="cond01_dense.data",
            traj="cond01_longer.lammpstrj"),
    2: dict(dir="cond02_EtOH2H2O8", data="cond02_EtOH2H2O8.data",
            traj="cond02_EtOH2H2O8.lammpstrj"),
    3: dict(dir="cond03_EtOH3H2O7", data="cond03_EtOH3H2O7.data",
            traj="cond03_EtOH3H2O7.lammpstrj"),
    4: dict(dir="cond04_EtOH4H2O6", data="cond04_EtOH4H2O6.data",
            traj="cond04_EtOH4H2O6.lammpstrj"),
    5: dict(dir="cond05_EtOH5H2O5", data="cond05_EtOH5H2O5.data",
            traj="cond05_EtOH5H2O5.lammpstrj"),
    6: dict(dir="cond06_EtOH6H2O4", data="cond06_EtOH6H2O4.data",
            traj="cond06_EtOH6H2O4.lammpstrj"),
    7: dict(dir="cond07_EtOH7H2O3", data="cond07_EtOH7H2O3.data",
            traj="cond07_EtOH7H2O3.lammpstrj"),
    8: dict(dir="cond08_EtOH8H2O2", data="cond08_EtOH8H2O2.data",
            traj="cond08_EtOH8H2O2.lammpstrj"),
    9: dict(dir="cond09_EtOH9H2O1", data="cond09_EtOH9H2O1.data",
            traj="cond09_EtOH9H2O1.lammpstrj"),
    10: dict(dir="cond10_pureEtOH", data="cond10_pureEtOH.data",
             traj="cond10_retry.lammpstrj"),
}
X = {i: i / 10.0 for i in range(11)}
EXPECTED = {0: (1194, 0), 1: (90, 10), 2: (80, 20), 3: (70, 30),
            4: (60, 40), 5: (50, 50), 6: (40, 60), 7: (30, 70),
            8: (20, 80), 9: (10, 90), 10: (0, 100)}

# RDF / shell settings
RMAX = 8.0
NBINS = 160          # 0.05 A bins
CO_CUT = 1.65        # initial ethanol O detection
OH_INIT = 1.25       # initial O-H detection
SIL_OH_CUT = 1.25
SIL_SI_OH_CUT = 2.0
RC_SENS = [3.0, 3.25, 3.5, 3.75, 4.0, 4.5, 5.0]
HB = dict(DA=3.5, HA=2.5, ANGLE=120.0)
NBLOCKS = {10: 2, 20: 4}


def parse_data(path):
    L = path.read_text(errors="ignore").splitlines()
    nat = int(next(l for l in L[:20] if "atoms" in l).split()[0])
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
    ids, types, pos = [], [], []
    for l in L[ai + 1:]:
        p = l.split()
        if len(p) < 6 or not p[0].isdigit():
            continue
        ids.append(int(p[0]))
        types.append(int(p[1]))
        pos.append([float(p[3]), float(p[4]), float(p[5])])
        if len(ids) >= nat:
            break
    return dict(nat=nat, box=np.asarray(box, float),
                ids=np.asarray(ids, int), types=np.asarray(types, int),
                pos=np.asarray(pos, float))


def parse_frames(path):
    lines = path.read_text(errors="ignore").splitlines()
    i = 0
    while i < len(lines):
        if not lines[i].startswith("ITEM: TIMESTEP"):
            i += 1
            continue
        step = int(lines[i + 1]); i += 2
        if not lines[i].startswith("ITEM: NUMBER OF ATOMS"):
            raise ValueError("bad frame")
        nat = int(lines[i + 1]); i += 2
        box_lines = [lines[i + k].split() for k in range(1, 4)]
        if any(len(b) != 2 for b in box_lines):
            raise ValueError("non-orthogonal box not supported")
        lengths = np.array([float(b[1]) - float(b[0]) for b in box_lines])
        i += 4
        if not lines[i].startswith("ITEM: ATOMS"):
            raise ValueError("bad atoms header")
        cols = lines[i].split()[2:]; i += 1
        ids = np.empty(nat, int); types = np.empty(nat, int)
        elems = []; pos = np.empty((nat, 3), float)
        for k in range(nat):
            p = lines[i + k].split()
            ids[k] = int(p[cols.index("id")])
            types[k] = int(p[cols.index("type")])
            elems.append(p[cols.index("element")])
            pos[k] = [float(p[cols.index("x")]),
                      float(p[cols.index("y")]),
                      float(p[cols.index("z")])]
        yield dict(step=step, nat=nat, box=lengths, ids=ids,
                   types=types, elems=elems, pos=pos)
        i += nat


def min_image_dist(a, b, box):
    d = a[:, None, :] - b[None, :, :]
    d -= np.round(d / box[None, None, :]) * box[None, None, :]
    return np.sqrt((d * d).sum(-1))


def min_image_vec(a, b, box):
    d = a - b
    d -= np.round(d / box) * box
    return d


def build_labels(data):
    ids, types, pos = data["ids"], data["types"], data["pos"]
    idx = {int(i): k for k, i in enumerate(ids)}

    def P(i):
        return pos[idx[int(i)]]

    sil_si = [int(i) for i, t in zip(ids, types) if int(i) <= 264 and t == 1]
    sil_o = [int(i) for i, t in zip(ids, types) if int(i) <= 264 and t == 2]
    sil_h = [int(i) for i, t in zip(ids, types) if int(i) <= 264 and t == 3]

    # Silica hydroxyl O-H pairs
    sil_oh = []
    for oi in sil_o:
        cand = sorted((np.linalg.norm(P(oi) - P(hi)), hi) for hi in sil_h)
        if cand and cand[0][0] <= SIL_OH_CUT:
            sil_oh.append((oi, cand[0][1]))
    # Surface Si = Si with at least one hydroxyl O within 2.0 A
    surface_si = []
    for si in sil_si:
        if any(np.linalg.norm(P(si) - P(oi)) <= SIL_SI_OH_CUT for oi, _ in sil_oh):
            surface_si.append(si)
    if len(surface_si) < 10:
        surface_si = list(sil_si)

    solv_o = [int(i) for i, t in zip(ids, types) if int(i) > 264 and t == 2]
    solv_c = [int(i) for i, t in zip(ids, types) if int(i) > 264 and t == 4]
    solv_h = [int(i) for i, t in zip(ids, types) if int(i) > 264 and t == 3]

    o_parent = {}
    for oi in solv_o:
        nC = sum(1 for ci in solv_c if np.linalg.norm(P(oi) - P(ci)) <= CO_CUT)
        if nC == 0:
            o_parent[oi] = "water"
        elif nC == 1:
            o_parent[oi] = "ethanol"
        else:
            o_parent[oi] = "ambiguous"

    # O-bound H donors; H on carbon are not donors
    h_donors = []
    for hi in solv_h:
        cand = []
        for oi in solv_o:
            d = np.linalg.norm(P(hi) - P(oi))
            if d <= OH_INIT:
                cand.append((d, "O", oi))
        for ci in solv_c:
            d = np.linalg.norm(P(hi) - P(ci))
            if d <= 1.35:
                cand.append((d, "C", ci))
        if cand:
            cand.sort()
            if cand[0][1] == "O":
                oi = cand[0][2]
                h_donors.append(dict(h=hi, o=oi, parent=o_parent.get(oi, "ambiguous")))

    n_w = sum(1 for v in o_parent.values() if v == "water")
    n_e = sum(1 for v in o_parent.values() if v == "ethanol")
    n_amb = sum(1 for v in o_parent.values() if v == "ambiguous")
    return dict(sil_si=sil_si, sil_o=sil_o, sil_h=sil_h,
                sil_oh=sil_oh, surface_si=surface_si,
                solv_o=solv_o, o_parent=o_parent,
                h_donors=h_donors, n_w=n_w, n_e=n_e, n_amb=n_amb)


def frame_pos(frame):
    return {int(i): frame["pos"][k] for k, i in enumerate(frame["ids"])}


def rdf_one(si_pos, o_pos, box):
    if len(si_pos) == 0 or len(o_pos) == 0:
        return np.full(NBINS, np.nan), np.full(NBINS, np.nan), np.linspace(0, RMAX, NBINS + 1)[:-1] + 0.5 * (RMAX / NBINS)
    d = min_image_dist(si_pos, o_pos, box).ravel()
    hist, edges = np.histogram(d, bins=NBINS, range=(0.0, RMAX))
    r = 0.5 * (edges[:-1] + edges[1:])
    dr = edges[1] - edges[0]
    V = float(np.prod(box))
    norm = len(si_pos) * len(o_pos) / V * 4.0 * math.pi * r * r * dr
    g = np.divide(hist, norm, out=np.zeros_like(hist, dtype=float), where=norm > 0)
    cn = np.cumsum(hist) / len(si_pos)
    return r, g, cn


def smooth(g):
    if not np.isfinite(g).all():
        return g
    win = 11 if len(g) >= 15 else (len(g) // 2 * 2 - 1)
    if win < 3:
        return g
    return savgol_filter(g, win, 2)


def peak_min(r, g):
    gs = smooth(g)
    m = (r >= 2.0) & (r <= 4.5)
    if not m.any():
        return (np.nan,) * 4
    ip = np.where(m)[0][np.argmax(gs[m])]
    peak_r, peak_g = float(r[ip]), float(gs[ip])
    # first local minimum after peak, 3.2-6.0 A
    for i in range(ip + 2, len(r) - 2):
        if r[i] > 6.0:
            break
        if r[i] >= 3.2 and gs[i] <= gs[i - 1] and gs[i] <= gs[i + 1]:
            return peak_r, peak_g, float(r[i]), float(gs[i])
    m2 = (r >= 4.0) & (r <= 6.0)
    if m2.any():
        i = np.where(m2)[0][np.argmin(gs[m2])]
        return peak_r, peak_g, float(r[i]), float(gs[i])
    return peak_r, peak_g, np.nan, np.nan


def block_stats(vals):
    vals = np.asarray(vals, float)
    vals = vals[np.isfinite(vals)]
    if len(vals) == 0:
        return np.nan, np.nan, np.nan
    mean = float(vals.mean())
    std = float(vals.std(ddof=1)) if len(vals) > 1 else 0.0
    n = int(NBLOCKS.get(len(vals), 2))
    n = max(2, min(n, len(vals)))
    blocks = np.array_split(vals, n)
    bm = np.array([b.mean() for b in blocks if len(b)])
    berr = float(bm.std(ddof=1) / math.sqrt(len(bm))) if len(bm) > 1 else 0.0
    return mean, std, berr


def hbond_per_donor(D, H, A, box):
    """Return per-donor H-bond counts using D-H-A geometry."""
    if len(D) == 0 or len(A) == 0:
        return np.zeros(len(D), int)
    dDA = min_image_dist(D, A, box)
    dHA = min_image_dist(H, A, box)
    v1 = min_image_vec(D, H, box)                 # nD x 3
    v2 = A[None, :, :] - H[:, None, :]            # nD x nA x 3
    v2 -= np.round(v2 / box[None, None, :]) * box[None, None, :]
    dot = np.einsum("id,ijd->ij", v1, v2)
    n1 = np.linalg.norm(v1, axis=1)[:, None]
    n2 = np.linalg.norm(v2, axis=2)
    cosang = np.divide(dot, n1 * n2, out=np.zeros_like(dot), where=(n1 * n2) > 0)
    ang = np.degrees(np.arccos(np.clip(cosang, -1.0, 1.0)))
    ok = (dDA <= HB["DA"]) & (dHA <= HB["HA"]) & (ang >= HB["ANGLE"])
    return ok.sum(axis=1)


def main():
    rdf_peak_rows = []
    cn_rows = []
    sens_rows = []
    pref_rows = []
    hb_frame_rows = []
    hb_summary_rows = []
    surf_rows = []
    plot_store = {}

    for i in range(11):
        meta = PROD[i]
        d = BASE / meta["dir"]
        cond = d.name
        x = X[i]
        data = parse_data(d / meta["data"])
        labels = build_labels(data)
        exp_w, exp_e = EXPECTED[i]
        print(f"=== {cond} x={x:.1f}: W={labels['n_w']} E={labels['n_e']} amb={labels['n_amb']} "
              f"surfaceSi={len(labels['surface_si'])}/{len(labels['sil_si'])}", flush=True)
        if (labels["n_w"], labels["n_e"]) != (exp_w, exp_e):
            print("  WARNING: count mismatch", flush=True)

        surf_rows.append(dict(
            composition=cond, x_ethanol=x,
            n_surface_Si=len(labels["surface_si"]),
            n_total_Si=len(labels["sil_si"]),
            surface_Si_ids=" ".join(str(v) for v in labels["surface_si"]),
            criterion="Si with at least one Si-OH O within 2.0 A at t=0",
            n_water_O=labels["n_w"], n_ethanol_O=labels["n_e"],
            n_ambiguous_O=labels["n_amb"],
            n_silica_OH=len(labels["sil_oh"]),
        ))

        frames = list(parse_frames(d / meta["traj"]))
        # RDF accumulators
        r = None
        acc = {k: dict(s=np.zeros(NBINS), s2=np.zeros(NBINS), n=0)
               for k in ("water", "ethanol", "total")}
        for fr in frames:
            pos = frame_pos(fr)
            si = np.array([pos[k] for k in labels["surface_si"]])
            # all solvent O
            o_all = np.array([pos[k] for k in labels["solv_o"]])
            r, g_tot, _ = rdf_one(si, o_all, fr["box"])
            acc["total"]["s"] += np.nan_to_num(g_tot)
            acc["total"]["s2"] += np.nan_to_num(g_tot) ** 2
            acc["total"]["n"] += 1
            for ptype, key in (("water", "water"), ("ethanol", "ethanol")):
                ids = [k for k in labels["solv_o"] if labels["o_parent"][k] == ptype]
                if not ids:
                    continue
                o = np.array([pos[k] for k in ids])
                _, g, _ = rdf_one(si, o, fr["box"])
                acc[key]["s"] += np.nan_to_num(g)
                acc[key]["s2"] += np.nan_to_num(g) ** 2
                acc[key]["n"] += 1

        rdf_curves = {}
        for key in ("water", "ethanol", "total"):
            n = acc[key]["n"]
            if n == 0:
                continue
            mean = acc[key]["s"] / n
            var = np.maximum(acc[key]["s2"] / n - mean ** 2, 0.0)
            std = np.sqrt(var)
            rdf_curves[key] = (mean, std, n)
            # save CSV
            oids = [k for k in labels["solv_o"]
                    if key == "total" or labels["o_parent"][k] == key]
            if len(oids):
                # CN from the mean RDF: 4 pi rho integral; approximate using histogram-free CN not saved.
                # Save r, g, g_std; RDF-derived CN is provided separately from direct counts.
                with (OUT / "rdf_data" / f"rdf_Si_O{key}_{cond}.csv").open("w", newline="") as f:
                    w = csv.writer(f)
                    w.writerow(["r_A", "g", "g_std", "n_frames"])
                    for rr, gg, ss in zip(r, mean, std):
                        w.writerow([f"{rr:.5f}", f"{gg:.6f}", f"{ss:.6f}", n])

        # peaks/minima
        rcut_total = 3.5
        for key in ("water", "ethanol", "total"):
            if key not in rdf_curves:
                rdf_peak_rows.append(dict(composition=cond, x_ethanol=x, species=key,
                                          peak_r_A=np.nan, peak_g=np.nan,
                                          min_r_A=np.nan, min_g=np.nan, n_frames=0))
                continue
            mean, std, n = rdf_curves[key]
            pr, pg, mr, mg = peak_min(r, mean)
            rdf_peak_rows.append(dict(composition=cond, x_ethanol=x, species=key,
                                      peak_r_A=pr, peak_g=pg, min_r_A=mr, min_g=mg,
                                      n_frames=n))
            if key == "total" and np.isfinite(mr) and 2.8 <= mr <= 5.5:
                rcut_total = float(mr)
        rcut_rdf = rcut_total
        # RDFs are noisy (10 frames, few molecules). Use a common 3.5 A
        # first-shell cutoff for composition comparisons; report the
        # apparent RDF minimum separately.
        rcut_total = 3.5
        plot_store[x] = dict(r=r, curves=rdf_curves, rcut=rcut_total)

        # frame-wise direct coordination and shell composition
        cut_list = sorted(set(RC_SENS + [round(rcut_total, 2)]))
        frame_vals = {c: dict(w=[], e=[], xs=[]) for c in cut_list}
        for fr in frames:
            pos = frame_pos(fr)
            si = np.array([pos[k] for k in labels["surface_si"]])
            o_all = np.array([pos[k] for k in labels["solv_o"]])
            dmin = min_image_dist(o_all, si, fr["box"]).min(axis=1)
            parents = [labels["o_parent"][k] for k in labels["solv_o"]]
            for c in cut_list:
                nw = int(np.sum((dmin < c) & np.array([p == "water" for p in parents])))
                ne = int(np.sum((dmin < c) & np.array([p == "ethanol" for p in parents])))
                frame_vals[c]["w"].append(nw / len(si))
                frame_vals[c]["e"].append(ne / len(si))
                frame_vals[c]["xs"].append(ne / (ne + nw) if (ne + nw) else np.nan)

        x_bulk = labels["n_e"] / (labels["n_w"] + labels["n_e"]) if (labels["n_w"] + labels["n_e"]) else np.nan
        # primary cutoff rows
        wm, ws, wb = block_stats(frame_vals[round(rcut_total, 2)]["w"])
        em, es, eb = block_stats(frame_vals[round(rcut_total, 2)]["e"])
        xm, xs, xb = block_stats(frame_vals[round(rcut_total, 2)]["xs"])
        cn_rows.append(dict(
            composition=cond, x_ethanol=x, rcut_A=rcut_total,
            rdf_total_first_min_A=rcut_rdf,
            CN_water_mean=wm, CN_water_std=ws, CN_water_blockerr=wb,
            CN_ethanol_mean=em, CN_ethanol_std=es, CN_ethanol_blockerr=eb,
            CN_total_mean=wm + em,
            n_surface_Si=len(labels["surface_si"]),
            n_frames=len(frames),
            method="oxygen-site by initial O parent; each O counted once",
        ))
        pref_rows.append(dict(
            composition=cond, x_ethanol_bulk=x_bulk, rcut_A=rcut_total,
            rdf_total_first_min_A=rcut_rdf,
            x_O_ethanol_shell_mean=xm, x_O_ethanol_shell_std=xs,
            x_O_ethanol_shell_blockerr=xb,
            Delta_x_O_mean=(xm - x_bulk) if np.isfinite(xm) else np.nan,
            Delta_x_O_std=xs,
            Delta_x_O_blockerr=xb,
            n_water_shell_mean=wm * len(labels["surface_si"]),
            n_ethanol_shell_mean=em * len(labels["surface_si"]),
            n_frames=len(frames),
            method="oxygen-site fraction from initial O parent; NOT molecular",
        ))

        # cutoff sensitivity
        for c in cut_list:
            wm, ws, _ = block_stats(frame_vals[c]["w"])
            em, es, _ = block_stats(frame_vals[c]["e"])
            xm, xs, _ = block_stats(frame_vals[c]["xs"])
            sens_rows.append(dict(
                composition=cond, x_ethanol=x, rcut_A=c,
                CN_water_mean=wm, CN_water_std=ws,
                CN_ethanol_mean=em, CN_ethanol_std=es,
                x_O_ethanol_shell_mean=xm, x_O_ethanol_shell_std=xs,
                Delta_x_O_mean=(xm - x_bulk) if np.isfinite(xm) else np.nan,
                Delta_x_O_std=xs,
            ))

        # H-bonds
        for frame_idx, fr in enumerate(frames):
            pos = frame_pos(fr)
            silO = np.array([pos[k] for k in labels["sil_o"]])
            silOH_O = np.array([pos[k] for k, _ in labels["sil_oh"]])
            silOH_H = np.array([pos[k] for _, k in labels["sil_oh"]])
            waterO_ids = [k for k in labels["solv_o"] if labels["o_parent"][k] == "water"]
            ethanolO_ids = [k for k in labels["solv_o"] if labels["o_parent"][k] == "ethanol"]
            waterO = np.array([pos[k] for k in waterO_ids])
            ethanolO = np.array([pos[k] for k in ethanolO_ids])
            wh = [h for h in labels["h_donors"] if h["parent"] == "water"]
            eh = [h for h in labels["h_donors"] if h["parent"] == "ethanol"]
            waterD = np.array([pos[h["o"]] for h in wh]); waterH = np.array([pos[h["h"]] for h in wh])
            ethD = np.array([pos[h["o"]] for h in eh]); ethH = np.array([pos[h["h"]] for h in eh])

            hb = {}
            hb["silicaOH_waterO"] = int(hbond_per_donor(silOH_O, silOH_H, waterO, fr["box"]).sum()) if len(waterO) else 0
            hb["silicaOH_ethanolO"] = int(hbond_per_donor(silOH_O, silOH_H, ethanolO, fr["box"]).sum()) if len(ethanolO) else 0
            hb["waterH_silicaO"] = int(hbond_per_donor(waterD, waterH, silO, fr["box"]).sum()) if len(waterD) else 0
            hb["ethanolH_silicaO"] = int(hbond_per_donor(ethD, ethH, silO, fr["box"]).sum()) if len(ethD) else 0
            hb["waterH_ethanolO"] = int(hbond_per_donor(waterD, waterH, ethanolO, fr["box"]).sum()) if (len(waterD) and len(ethanolO)) else 0
            hb["ethanolH_waterO"] = int(hbond_per_donor(ethD, ethH, waterO, fr["box"]).sum()) if (len(ethD) and len(waterO)) else 0
            donor_counts = {
                "silicaOH_waterO": len(labels["sil_oh"]), "silicaOH_ethanolO": len(labels["sil_oh"]),
                "waterH_silicaO": len(waterD), "ethanolH_silicaO": len(ethD),
                "waterH_ethanolO": len(waterD), "ethanolH_waterO": len(ethD),
            }
            for typ, count in hb.items():
                hb_frame_rows.append(dict(
                    composition=cond, x_ethanol=x, frame=frame_idx, timestep=fr["step"],
                    type=typ, count=count, n_donors=donor_counts[typ],
                    count_per_donor=(count / donor_counts[typ]) if donor_counts[typ] else np.nan,
                    count_per_surface_Si=(count / len(labels["surface_si"])) if len(labels["surface_si"]) else np.nan,
                ))

        # H-bond summary
        for typ in ("silicaOH_waterO", "silicaOH_ethanolO", "waterH_silicaO",
                    "ethanolH_silicaO", "waterH_ethanolO", "ethanolH_waterO"):
            vals = [r["count"] for r in hb_frame_rows if r["composition"] == cond and r["type"] == typ]
            if not vals:
                continue
            mean, std, berr = block_stats(vals)
            nd = next((r["n_donors"] for r in hb_frame_rows if r["composition"] == cond and r["type"] == typ), 0)
            hb_summary_rows.append(dict(
                composition=cond, x_ethanol=x, type=typ,
                mean=mean, std=std, blockerr=berr, n_donors=nd,
                mean_per_donor=(mean / nd) if nd else np.nan,
                mean_per_surface_Si=(mean / len(labels["surface_si"])) if len(labels["surface_si"]) else np.nan,
                n_frames=len(vals),
                method="geometric D-A/H-A/angle contacts under initial-parent labels; not confirmed bonds",
            ))

    # Write CSVs
    def write_csv(name, rows, fields):
        with (OUT / name).open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=fields)
            w.writeheader(); w.writerows(rows)

    write_csv("rdf_peaks_minima.csv", rdf_peak_rows,
              ["composition", "x_ethanol", "species", "peak_r_A", "peak_g",
               "min_r_A", "min_g", "n_frames"])
    write_csv("coordination_numbers.csv", cn_rows,
              ["composition", "x_ethanol", "rcut_A", "rdf_total_first_min_A", "CN_water_mean", "CN_water_std",
               "CN_water_blockerr", "CN_ethanol_mean", "CN_ethanol_std",
               "CN_ethanol_blockerr", "CN_total_mean", "n_surface_Si",
               "n_frames", "method"])
    write_csv("cutoff_sensitivity.csv", sens_rows,
              ["composition", "x_ethanol", "rcut_A", "rdf_total_first_min_A", "CN_water_mean", "CN_water_std",
               "CN_ethanol_mean", "CN_ethanol_std", "x_O_ethanol_shell_mean",
               "x_O_ethanol_shell_std", "Delta_x_O_mean", "Delta_x_O_std"])
    write_csv("preferential_solvation_summary.csv", pref_rows,
              ["composition", "x_ethanol_bulk", "rcut_A", "rdf_total_first_min_A", "x_O_ethanol_shell_mean",
               "x_O_ethanol_shell_std", "x_O_ethanol_shell_blockerr", "Delta_x_O_mean",
               "Delta_x_O_std", "Delta_x_O_blockerr", "n_water_shell_mean",
               "n_ethanol_shell_mean", "n_frames", "method"])
    write_csv("hbonds_framewise.csv", hb_frame_rows,
              ["composition", "x_ethanol", "frame", "timestep", "type", "count",
               "n_donors", "count_per_donor", "count_per_surface_Si"])
    write_csv("hbond_summary.csv", hb_summary_rows,
              ["composition", "x_ethanol", "type", "mean", "std", "blockerr", "n_donors",
               "mean_per_donor", "mean_per_surface_Si", "n_frames", "method"])
    write_csv("surface_si.csv", surf_rows,
              ["composition", "x_ethanol", "n_surface_Si", "n_total_Si",
               "surface_Si_ids", "criterion", "n_water_O", "n_ethanol_O",
               "n_ambiguous_O", "n_silica_OH"])

    # Copy integrity report into this folder
    for src, dst in [
        (INTEG / "integrity_report.txt", "molecular_integrity_report.txt"),
        (INTEG / "composition_integrity_summary.csv", "molecular_integrity_summary.csv"),
    ]:
        if src.exists():
            shutil.copy2(src, OUT / dst)

    # ---------------- plots ----------------
    plt.rcParams.update({
        "font.family": "serif", "font.size": 11,
        "axes.labelsize": 12, "axes.titlesize": 12, "axes.titleweight": "bold",
        "legend.fontsize": 7, "savefig.dpi": 1200, "savefig.bbox": "tight",
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.grid": True, "grid.alpha": 0.2,
    })

    def plot_rdf(key, xlist, fname, title):
        fig, ax = plt.subplots(figsize=(6.4, 3.8))
        for xx in xlist:
            if xx not in plot_store:
                continue
            st = plot_store[xx]
            if key not in st["curves"]:
                continue
            g, s, n = st["curves"][key]
            mask = st["r"] >= 2.5
            gp = smooth(g)
            ax.plot(st["r"][mask], gp[mask], lw=1.2, label=f"x={xx:.1f}")
            ax.fill_between(st["r"][mask], np.maximum(gp[mask] - s[mask], 0),
                            gp[mask] + s[mask], alpha=0.08, lw=0)
        ax.set_xlim(2.5, 6.5)
        ax.set_ylim(0, 9)
        ax.set_xlabel("r (Å)")
        ax.set_ylabel("g(r)")
        ax.set_title(title)
        ax.legend(ncol=2)
        fig.tight_layout()
        fig.savefig(OUT / f"{fname}.pdf"); fig.savefig(OUT / f"{fname}.png")
        plt.close(fig)

    plot_rdf("water", [0.0, 0.2, 0.4, 0.6, 0.8], "rdf_Si_Owater_selected_1200",
             "Si(surface)–O(water-parent) — oxygen-site RDF")
    plot_rdf("ethanol", [0.2, 0.4, 0.6, 0.8, 1.0], "rdf_Si_Oethanol_selected_1200",
             "Si(surface)–O(ethanol-parent) — oxygen-site RDF")

    # CN plot
    fig, ax = plt.subplots(figsize=(5.8, 3.6))
    xv = [r["x_ethanol"] for r in cn_rows]
    ax.errorbar(xv, [r["CN_water_mean"] for r in cn_rows],
                yerr=[r["CN_water_blockerr"] for r in cn_rows],
                fmt="o-", color="#2A9D8F", capsize=3, ms=5, label="water-parent O")
    ax.errorbar(xv, [r["CN_ethanol_mean"] for r in cn_rows],
                yerr=[r["CN_ethanol_blockerr"] for r in cn_rows],
                fmt="s-", color="#E76F51", capsize=3, ms=5, label="ethanol-parent O")
    ax.set_xlabel(r"bulk $x_{\mathrm{EtOH}}$")
    ax.set_ylabel("O coordination per surface Si")
    ax.set_title("First-shell oxygen coordination (oxygen-site)")
    ax.legend()
    fig.tight_layout(); fig.savefig(OUT / "cn_vs_bulk_1200.pdf"); fig.savefig(OUT / "cn_vs_bulk_1200.png"); plt.close(fig)

    # Preferential plot
    fig, ax = plt.subplots(figsize=(5.8, 3.6))
    ax.axhline(0, color="#264653", lw=1.0, ls="--", label="ideal mixing")
    ax.axhspan(-0.02, 0.02, color="#264653", alpha=0.08)
    ax.errorbar([r["x_ethanol_bulk"] for r in pref_rows],
                [r["Delta_x_O_mean"] for r in pref_rows],
                yerr=[r["Delta_x_O_blockerr"] for r in pref_rows],
                fmt="o-", color="#E76F51", capsize=3, ms=5, label=r"$\Delta x_O$")
    ax.set_xlabel(r"bulk $x_{\mathrm{EtOH}}$")
    ax.set_ylabel(r"$\Delta x_O$ (oxygen-site)")
    ax.set_title("Oxygen-site enrichment — exploratory")
    ax.legend()
    fig.tight_layout(); fig.savefig(OUT / "delta_x_O_vs_bulk_1200.pdf"); fig.savefig(OUT / "delta_x_O_vs_bulk_1200.png"); plt.close(fig)

    # xshell plot
    fig, ax = plt.subplots(figsize=(5.4, 3.6))
    ax.plot([0, 1], [0, 1], "--", color="#264653", lw=1.0, label="ideal (y=x)")
    ax.errorbar([r["x_ethanol_bulk"] for r in pref_rows],
                [r["x_O_ethanol_shell_mean"] for r in pref_rows],
                yerr=[r["x_O_ethanol_shell_blockerr"] for r in pref_rows],
                fmt="o-", color="#2A9D8F", capsize=3, ms=5, label="oxygen-site shell")
    ax.set_xlabel(r"bulk $x_{\mathrm{EtOH}}$")
    ax.set_ylabel(r"$x_O$ ethanol-parent in shell")
    ax.set_title("Oxygen-site shell composition — exploratory")
    ax.legend()
    fig.tight_layout(); fig.savefig(OUT / "xshell_O_vs_bulk_1200.pdf"); fig.savefig(OUT / "xshell_O_vs_bulk_1200.png"); plt.close(fig)

    # Cutoff sensitivity of Delta x_O
    fig, ax = plt.subplots(figsize=(5.8, 3.6))
    for c in [3.0, 3.5, 4.0, 4.5, 5.0]:
        rows = [r for r in sens_rows if abs(r["rcut_A"] - c) < 1e-6]
        if rows:
            ax.plot([r["x_ethanol"] for r in rows], [r["Delta_x_O_mean"] for r in rows],
                    "o-", ms=3, label=f"{c:.1f} Å")
    ax.axhline(0, color="#264653", lw=1.0, ls="--")
    ax.set_xlabel(r"bulk $x_{\mathrm{EtOH}}$")
    ax.set_ylabel(r"$\Delta x_O$")
    ax.set_title("Cutoff sensitivity (oxygen-site)")
    ax.legend()
    fig.tight_layout(); fig.savefig(OUT / "delta_x_O_cutoff_sensitivity_1200.pdf"); fig.savefig(OUT / "delta_x_O_cutoff_sensitivity_1200.png"); plt.close(fig)

    # H-bond plot (counts per frame, split)
    fig, ax = plt.subplots(figsize=(6.0, 3.8))
    for typ, color, lab in [
        ("silicaOH_waterO", "#2A9D8F", "silica OH → water O"),
        ("silicaOH_ethanolO", "#E76F51", "silica OH → ethanol O"),
        ("waterH_silicaO", "#264653", "water H → silica O"),
        ("ethanolH_silicaO", "#B5651D", "ethanol H → silica O"),
        ("waterH_ethanolO", "#6A4C93", "water H → ethanol O"),
        ("ethanolH_waterO", "#8D6E63", "ethanol H → water O"),
    ]:
        rows = [r for r in hb_summary_rows if r["type"] == typ]
        if rows:
            ax.errorbar([r["x_ethanol"] for r in rows], [r["mean_per_donor"] for r in rows],
                        yerr=[r["blockerr"] / r["n_donors"] if r["n_donors"] else 0 for r in rows],
                        fmt="o-", color=color, capsize=2, ms=3, label=lab)
    ax.set_xlabel(r"bulk $x_{\mathrm{EtOH}}$")
    ax.set_ylabel("H-bond contacts per donor")
    ax.set_title("H-bond contacts (initial-parent labels; exploratory)")
    ax.legend(ncol=2)
    fig.tight_layout(); fig.savefig(OUT / "hbonds_vs_bulk_1200.pdf"); fig.savefig(OUT / "hbonds_vs_bulk_1200.png"); plt.close(fig)

    print("WROTE", OUT)
    print("RDF peak/min rows", len(rdf_peak_rows), "CN rows", len(cn_rows),
          "pref rows", len(pref_rows), "HB summary", len(hb_summary_rows))


if __name__ == "__main__":
    main()
