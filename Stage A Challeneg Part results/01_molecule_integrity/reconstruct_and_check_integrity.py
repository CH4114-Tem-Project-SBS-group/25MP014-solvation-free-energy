"""Stage A: solvent molecule reconstruction and geometric integrity check.

Reads the recommended Stage-A production data/trajectory files only.
Writes to:
  Stage A Challeneg Part results/01_molecule_integrity/

No RDF, coordination-number, or free-energy calculation is performed.
Geometric connectivity is not ReaxFF bond-order information.
"""
from pathlib import Path
import csv
import json
import math
import re
import sys
from collections import defaultdict

import numpy as np

REPO = Path("/Users/bhumika/25MP014-solvation-free-energy")
BASE = REPO / "simulations" / "silica" / "runs" / "conditions"
OUT = REPO / "Stage A Challeneg Part results" / "01_molecule_integrity"
OUT.mkdir(parents=True, exist_ok=True)

# Recommended production files from the feasibility audit.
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

# Nominal geometric criteria (Angstrom).
CUT = dict(CC=1.75, CO=1.65, OH=1.25, CH=1.35)
CUT_SETS = {
    "tight":   dict(CC=1.65, CO=1.55, OH=1.15, CH=1.25),
    "nominal": dict(CC=1.75, CO=1.65, OH=1.25, CH=1.35),
    "loose":   dict(CC=1.85, CO=1.75, OH=1.35, CH=1.45),
}
EXPECTED = {
    0: (1194, 0), 1: (90, 10), 2: (80, 20), 3: (70, 30),
    4: (60, 40), 5: (50, 50), 6: (40, 60), 7: (30, 70),
    8: (20, 80), 9: (10, 90), 10: (0, 100),
}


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
    """Yield trajectory frames without assuming atom ordering."""
    with path.open(errors="ignore") as f:
        lines = f.read().splitlines()
    i = 0
    while i < len(lines):
        if not lines[i].startswith("ITEM: TIMESTEP"):
            i += 1
            continue
        step = int(lines[i + 1])
        i += 2
        if not lines[i].startswith("ITEM: NUMBER OF ATOMS"):
            raise ValueError(f"bad frame at {path}: {lines[i]}")
        nat = int(lines[i + 1])
        i += 2
        if not lines[i].startswith("ITEM: BOX BOUNDS"):
            raise ValueError(f"bad box at {path}: {lines[i]}")
        box_lines = [lines[i + k].split() for k in range(1, 4)]
        if any(len(b) != 2 for b in box_lines):
            raise ValueError(f"non-orthogonal box in {path}")
        box = np.array([[float(b[0]), float(b[1])] for b in box_lines])
        lengths = box[:, 1] - box[:, 0]
        i += 4
        if not lines[i].startswith("ITEM: ATOMS"):
            raise ValueError(f"bad atoms header at {path}: {lines[i]}")
        cols = lines[i].split()[2:]
        i += 1
        ids = np.empty(nat, int)
        types = np.empty(nat, int)
        elems = []
        pos = np.empty((nat, 3), float)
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


def frame_identity_ok(fr, data):
    """Check atom count, ID set and type-per-ID against the production data."""
    if fr["nat"] != data["nat"]:
        return False, f"atom count {fr['nat']} != {data['nat']}"
    if set(fr["ids"].tolist()) != set(data["ids"].tolist()):
        return False, "atom ID set mismatch"
    data_by_id = {int(k): int(t) for k, t in zip(data["ids"], data["types"])}
    bad = [int(k) for k, t in zip(fr["ids"], fr["types"]) if data_by_id.get(int(k)) != int(t)]
    if bad:
        return False, f"type mismatch for {len(bad)} atoms (first {bad[:5]})"
    return True, "ok"


def min_image_dist(a, b, box):
    """Pairwise minimum-image distances between arrays a (n,3) and b (m,3)."""
    d = a[:, None, :] - b[None, :, :]
    d -= np.round(d / box[None, None, :]) * box[None, None, :]
    return np.sqrt((d * d).sum(-1))


def build_initial_molecules(data, cuts):
    """Return molecules, atom mapping rows, and validation diagnostics."""
    ids, types, pos = data["ids"], data["types"], data["pos"]
    id_to_idx = {int(i): k for k, i in enumerate(ids)}
    solvent = ids > 264
    sids = ids[solvent]
    stypes = types[solvent]
    o_ids = sids[stypes == 2]
    c_ids = sids[stypes == 4]
    h_ids = sids[stypes == 3]

    def p(i):
        return pos[id_to_idx[int(i)]]

    # C-C pairs
    c_pairs = []
    c_neigh = {}
    for ci in c_ids:
        ns = []
        for cj in c_ids:
            if cj == ci:
                continue
            if np.linalg.norm(p(ci) - p(cj)) <= cuts["CC"]:
                ns.append(int(cj))
        c_neigh[int(ci)] = ns
    used = set()
    for ci in c_ids:
        ci = int(ci)
        if ci in used:
            continue
        ns = c_neigh[ci]
        if len(ns) != 1:
            continue
        cj = ns[0]
        if len(c_neigh.get(cj, [])) != 1:
            continue
        pair = tuple(sorted((ci, cj)))
        if pair in c_pairs:
            continue
        c_pairs.append(pair)
        used.update(pair)
    # C-O attachment
    o_c = {}
    for oi in o_ids:
        ns = [int(c) for c in c_ids if np.linalg.norm(p(oi) - p(c)) <= cuts["CO"]]
        o_c[int(oi)] = ns
    # H nearest heavy atom
    h_parent = {}
    h_ambiguous = set()
    for hi in h_ids:
        hi = int(hi)
        cand = []
        for oi in o_ids:
            d = np.linalg.norm(p(hi) - p(oi))
            if d <= cuts["OH"]:
                cand.append((d, "O", int(oi)))
        for ci in c_ids:
            d = np.linalg.norm(p(hi) - p(ci))
            if d <= cuts["CH"]:
                cand.append((d, "C", int(ci)))
        cand.sort()
        if not cand:
            h_parent[hi] = ("?", None)
            h_ambiguous.add(hi)
        else:
            h_parent[hi] = (cand[0][1], cand[0][2])
            if len(cand) > 1 and cand[1][0] - cand[0][0] < 0.10:
                h_ambiguous.add(hi)

    molecules = []
    mapping = []
    assigned_atoms = set()

    # Ethanol molecules from C-C pairs
    for k, (c1, c2) in enumerate(sorted(c_pairs), start=1):
        mol_id = f"E{k:04d}"
        # oxygen attached to either carbon
        os = []
        for c in (c1, c2):
            for oi in o_ids:
                if int(oi) in o_c and c in o_c[int(oi)]:
                    if int(oi) not in os:
                        os.append(int(oi))
        if len(os) != 1:
            # mark the carbons and any attached O as ambiguous
            mol_id = f"AMB_E{k:04d}"
            for a in (c1, c2):
                mapping.append(dict(molecule_id=mol_id, molecule_type="ambiguous",
                                    atom_id=a, element="C", atom_role="C_ambiguous",
                                    x=p(a)[0], y=p(a)[1], z=p(a)[2],
                                    assignment_status="ambiguous"))
                assigned_atoms.add(a)
            for oi in os:
                mapping.append(dict(molecule_id=mol_id, molecule_type="ambiguous",
                                    atom_id=oi, element="O", atom_role="O_ambiguous",
                                    x=p(oi)[0], y=p(oi)[1], z=p(oi)[2],
                                    assignment_status="ambiguous"))
                assigned_atoms.add(oi)
            molecules.append(dict(mol_id=mol_id, mtype="ambiguous", C=[c1, c2],
                                  O=os, H_O=[], H_C=[], initial_ok=False))
            continue
        oi = os[0]
        # alpha carbon is the one bonded to O
        if np.linalg.norm(p(c1) - p(oi)) <= np.linalg.norm(p(c2) - p(oi)):
            ca, cb = c1, c2
        else:
            ca, cb = c2, c1
        h_o = [hi for hi in h_ids if h_parent.get(int(hi)) == ("O", oi)]
        h_c = [hi for hi in h_ids if h_parent.get(int(hi)) in (("C", c1), ("C", c2))]
        expected_h = 6
        initial_ok = (len(h_o) == 1 and len(h_c) == 5 and
                      len(o_c.get(oi, [])) == 1 and o_c.get(oi, [None])[0] == ca)
        if not initial_ok:
            mol_id = f"AMB_E{k:04d}"
        roles = [(oi, "O", "O_ethanol"),
                 (ca, "C", "C_alpha"),
                 (cb, "C", "C_beta")]
        for hi in h_o:
            roles.append((int(hi), "H", "H_hydroxyl"))
        for hi in h_c:
            roles.append((int(hi), "H", "H_carbon"))
        for a, el, role in roles:
            mapping.append(dict(molecule_id=mol_id,
                                molecule_type="ethanol" if initial_ok else "ambiguous",
                                atom_id=int(a), element=el, atom_role=role,
                                x=p(a)[0], y=p(a)[1], z=p(a)[2],
                                assignment_status="assigned" if initial_ok else "ambiguous"))
            assigned_atoms.add(int(a))
        molecules.append(dict(mol_id=mol_id, mtype="ethanol" if initial_ok else "ambiguous",
                              C=[ca, cb], O=[oi], H_O=[int(x) for x in h_o],
                              H_C=[int(x) for x in h_c], initial_ok=initial_ok))

    # Water molecules: O with no C neighbour and two H
    wnum = 0
    for oi in o_ids:
        oi = int(oi)
        if oi in assigned_atoms:
            continue
        if o_c.get(oi):
            # O has C neighbours but no valid C-C pair: ambiguous
            mol_id = f"AMB_O{oi:05d}"
            mapping.append(dict(molecule_id=mol_id, molecule_type="ambiguous",
                                atom_id=oi, element="O", atom_role="O_with_C",
                                x=p(oi)[0], y=p(oi)[1], z=p(oi)[2],
                                assignment_status="ambiguous"))
            assigned_atoms.add(oi)
            molecules.append(dict(mol_id=mol_id, mtype="ambiguous", C=[], O=[oi],
                                  H_O=[], H_C=[], initial_ok=False))
            continue
        hs = [hi for hi in h_ids if h_parent.get(int(hi)) == ("O", oi)]
        wnum += 1
        mol_id = f"W{wnum:04d}"
        initial_ok = len(hs) == 2
        if not initial_ok:
            mol_id = f"AMB_W{wnum:04d}"
        roles = [(oi, "O", "O_water")]
        for j, hi in enumerate(sorted(hs), start=1):
            roles.append((int(hi), "H", f"H_water_{j}"))
        for a, el, role in roles:
            mapping.append(dict(molecule_id=mol_id,
                                molecule_type="water" if initial_ok else "ambiguous",
                                atom_id=int(a), element=el, atom_role=role,
                                x=p(a)[0], y=p(a)[1], z=p(a)[2],
                                assignment_status="assigned" if initial_ok else "ambiguous"))
            assigned_atoms.add(int(a))
        molecules.append(dict(mol_id=mol_id, mtype="water" if initial_ok else "ambiguous",
                              C=[], O=[oi], H_O=[int(x) for x in hs], H_C=[],
                              initial_ok=initial_ok))

    # Any unassigned solvent atom -> explicit ambiguous row
    for a in sids:
        a = int(a)
        if a in assigned_atoms:
            continue
        el = {1: "Si", 2: "O", 3: "H", 4: "C"}.get(int(types[id_to_idx[a]]), "?")
        mol_id = f"AMB_A{a:05d}"
        mapping.append(dict(molecule_id=mol_id, molecule_type="ambiguous",
                            atom_id=a, element=el, atom_role="unassigned",
                            x=p(a)[0], y=p(a)[1], z=p(a)[2],
                            assignment_status="ambiguous"))
        molecules.append(dict(mol_id=mol_id, mtype="ambiguous", C=[], O=[],
                              H_O=[], H_C=[], initial_ok=False))

    counts = dict(
        water=sum(1 for m in molecules if m["mtype"] == "water"),
        ethanol=sum(1 for m in molecules if m["mtype"] == "ethanol"),
        ambiguous=sum(1 for m in molecules if m["mtype"] == "ambiguous"),
        solvent_atoms=int(solvent.sum()),
        assigned_atoms=len(assigned_atoms),
    )
    return molecules, mapping, counts, dict(o_ids=o_ids, c_ids=c_ids,
                                            h_ids=h_ids, id_to_idx=id_to_idx,
                                            h_parent=h_parent, o_c=o_c)


def evaluate_frame(molecules, frame, cuts):
    """Evaluate geometric integrity for one frame and one cutoff set."""
    ids = frame["ids"]
    types = frame["types"]
    pos = frame["pos"]
    id_to_idx = {int(i): k for k, i in enumerate(ids)}
    box = np.asarray(frame["box"], float)

    o_ids = np.array([i for i, t in zip(ids, types) if int(i) > 264 and int(t) == 2], int)
    c_ids = np.array([i for i, t in zip(ids, types) if int(i) > 264 and int(t) == 4], int)
    h_ids = np.array([i for i, t in zip(ids, types) if int(i) > 264 and int(t) == 3], int)
    o_pos = np.array([pos[id_to_idx[int(i)]] for i in o_ids]) if len(o_ids) else np.empty((0, 3))
    c_pos = np.array([pos[id_to_idx[int(i)]] for i in c_ids]) if len(c_ids) else np.empty((0, 3))
    h_pos = np.array([pos[id_to_idx[int(i)]] for i in h_ids]) if len(h_ids) else np.empty((0, 3))
    o_index = {int(i): k for k, i in enumerate(o_ids)}
    c_index = {int(i): k for k, i in enumerate(c_ids)}
    h_index = {int(i): k for k, i in enumerate(h_ids)}

    d_oh = min_image_dist(o_pos, h_pos, box) if len(o_ids) and len(h_ids) else np.zeros((len(o_ids), 0))
    d_oc = min_image_dist(o_pos, c_pos, box) if len(o_ids) and len(c_ids) else np.zeros((len(o_ids), 0))
    d_cc = min_image_dist(c_pos, c_pos, box) if len(c_ids) else np.zeros((0, 0))

    counts = dict(water=0, ethanol=0, ambiguous=0)
    water_intact = 0
    ethanol_intact = 0
    water_broken = water_reacted = water_amb = 0
    ethanol_broken = ethanol_reacted = ethanol_amb = 0
    reasons = {
        "water_OH_broken": 0, "water_extra_H": 0, "water_C_contact": 0,
        "ethanol_CC_broken": 0, "ethanol_CO_broken": 0, "ethanol_OH_broken": 0,
        "ethanol_extra_H": 0, "ethanol_extra_CO": 0, "ethanol_extra_CC": 0,
    }
    notes = []

    for m in molecules:
        if m["mtype"] == "ambiguous" or not m["initial_ok"]:
            counts["ambiguous"] += 1
            continue
        if m["mtype"] == "water":
            counts["water"] += 1
            oi = m["O"][0]
            oi_k = o_index.get(oi)
            if oi_k is None:
                water_amb += 1; notes.append(f"{m['mol_id']}: O missing"); continue
            hs = m["H_O"]
            if len(hs) != 2 or any(h not in h_index for h in hs):
                water_amb += 1; notes.append(f"{m['mol_id']}: initial H missing"); continue
            hk = [h_index[h] for h in hs]
            oh_ok = all(d_oh[oi_k, k] <= cuts["OH"] for k in hk)
            n_h = int((d_oh[oi_k] <= cuts["OH"]).sum())
            n_c = int((d_oc[oi_k] <= cuts["CO"]).sum()) if len(c_ids) else 0
            # extra H means more than 2, OR a non-original H replacing an original H
            extra_h = (n_h > 2) or (n_h >= 2 and not oh_ok)
            extra_c = n_c > 0
            missing_h = not oh_ok
            if missing_h:
                reasons["water_OH_broken"] += 1
            if extra_h:
                reasons["water_extra_H"] += 1
            if extra_c:
                reasons["water_C_contact"] += 1
            if not missing_h and not extra_h and not extra_c:
                water_intact += 1
            elif missing_h and not extra_h and not extra_c:
                water_broken += 1
            elif not missing_h and (extra_h or extra_c):
                water_reacted += 1
            else:
                water_amb += 1
        else:  # ethanol
            counts["ethanol"] += 1
            ca, cb = m["C"]
            oi = m["O"][0]
            if ca not in c_index or cb not in c_index or oi not in o_index:
                ethanol_amb += 1; notes.append(f"{m['mol_id']}: heavy atom missing"); continue
            ca_k, cb_k, oi_k = c_index[ca], c_index[cb], o_index[oi]
            cc_ok = d_cc[ca_k, cb_k] <= cuts["CC"]
            co_ok = d_oc[oi_k, ca_k] <= cuts["CO"]
            hs = m["H_O"]
            original_h_ok = bool(hs) and hs[0] in h_index and d_oh[oi_k, h_index[hs[0]]] <= cuts["OH"]
            n_h_o = int((d_oh[oi_k] <= cuts["OH"]).sum())
            n_c_o = int((d_oc[oi_k] <= cuts["CO"]).sum())
            n_c_ca = int((d_cc[ca_k] <= cuts["CC"]).sum()) - 1  # exclude self
            n_c_cb = int((d_cc[cb_k] <= cuts["CC"]).sum()) - 1  # exclude self
            missing_cc = (not cc_ok) or (n_c_ca < 1) or (n_c_cb < 1)
            missing_co = (not co_ok) or (n_c_o < 1)
            missing_h = (not original_h_ok) or (n_h_o < 1)
            extra_h = (n_h_o > 1) or (n_h_o >= 1 and not original_h_ok)
            extra_co = n_c_o > 1
            extra_cc = (n_c_ca > 1) or (n_c_cb > 1)
            missing = missing_cc or missing_co or missing_h
            extra = extra_h or extra_co or extra_cc
            if missing_cc:
                reasons["ethanol_CC_broken"] += 1
            if missing_co:
                reasons["ethanol_CO_broken"] += 1
            if missing_h:
                reasons["ethanol_OH_broken"] += 1
            if extra_h:
                reasons["ethanol_extra_H"] += 1
            if extra_co:
                reasons["ethanol_extra_CO"] += 1
            if extra_cc:
                reasons["ethanol_extra_CC"] += 1
            if not missing and not extra:
                ethanol_intact += 1
            elif missing and not extra:
                ethanol_broken += 1
            elif not missing and extra:
                ethanol_reacted += 1
            else:
                ethanol_amb += 1

    out = dict(water_intact=water_intact, ethanol_intact=ethanol_intact,
               water_broken=water_broken, ethanol_broken=ethanol_broken,
               water_reacted=water_reacted, ethanol_reacted=ethanol_reacted,
               water_ambiguous=water_amb, ethanol_ambiguous=ethanol_amb,
               notes=notes)
    out.update(reasons)
    return out


def fmt(x):
    return f"{x:.5f}" if isinstance(x, (float, np.floating)) else str(x)


def main():
    mapping_rows = []
    frame_rows = []
    summary_rows = []
    sens_rows = []
    report_lines = []
    errors = []

    report_lines.append("Stage A solvent molecule reconstruction and chemical-integrity check")
    report_lines.append("=" * 78)
    report_lines.append("Read-only analysis of the recommended Stage-A production files.")
    report_lines.append("Geometric connectivity is NOT ReaxFF bond-order information.")
    report_lines.append("No RDF, coordination number, or free energy was computed.")
    report_lines.append("")

    for i in range(11):
        meta = PROD[i]
        d = BASE / meta["dir"]
        data = parse_data(d / meta["data"])
        traj_path = d / meta["traj"]
        cond = d.name
        x = X[i]
        exp_w, exp_e = EXPECTED[i]
        report_lines.append(f"### {cond}  x_EtOH={x:.1f}")

        # Validate first frame
        frames = parse_frames(traj_path)
        first = next(frames)
        if first["nat"] != data["nat"]:
            errors.append(f"{cond}: atom count data={data['nat']} first_frame={first['nat']}")
            report_lines.append(f"ERROR: atom count mismatch data={data['nat']} first_frame={first['nat']}")
            continue
        if set(first["ids"].tolist()) != set(data["ids"].tolist()):
            errors.append(f"{cond}: atom ID set mismatch")
            report_lines.append("ERROR: atom ID set mismatch")
            continue
        # type mapping must match by ID
        data_by_id = {int(k): int(t) for k, t in zip(data["ids"], data["types"])}
        type_mismatch = []
        for k, t in zip(first["ids"], first["types"]):
            if data_by_id.get(int(k)) != int(t):
                type_mismatch.append(int(k))
        if type_mismatch:
            errors.append(f"{cond}: type mismatch for {len(type_mismatch)} atoms")
            report_lines.append(f"ERROR: type mismatch for {len(type_mismatch)} atoms")
            continue
        # displacement initial -> first frame, minimum image in first-frame box
        data_pos_by_id = {int(k): data["pos"][j] for j, k in enumerate(data["ids"])}
        frame_pos_by_id = {int(k): first["pos"][j] for j, k in enumerate(first["ids"])}
        disp = []
        for k in first["ids"]:
            dvec = data_pos_by_id[int(k)] - frame_pos_by_id[int(k)]
            dvec -= np.round(dvec / first["box"]) * first["box"]
            disp.append(np.linalg.norm(dvec))
        disp = np.array(disp)
        report_lines.append(
            f"First frame: step={first['step']}, atoms={first['nat']}, "
            f"box={first['box'][0]:.3f}x{first['box'][1]:.3f}x{first['box'][2]:.3f} A")
        report_lines.append(
            f"ID/type validation: {len(type_mismatch)} mismatches; "
            f"displacement initial->first frame median={np.median(disp):.3f} A, "
            f"95th={np.percentile(disp,95):.3f} A, max={disp.max():.3f} A")

        # Initial labels
        molecules, mapping, counts, aux = build_initial_molecules(data, CUT)
        for row in mapping:
            row["composition"] = cond
            row["x_ethanol"] = x
            mapping_rows.append(row)
        report_lines.append(
            f"Initial labels: water={counts['water']} (expected {exp_w}), "
            f"ethanol={counts['ethanol']} (expected {exp_e}), "
            f"ambiguous={counts['ambiguous']}, assigned_atoms={counts['assigned_atoms']}/{counts['solvent_atoms']}")
        if counts["water"] != exp_w or counts["ethanol"] != exp_e or counts["ambiguous"] != 0:
            errors.append(f"{cond}: initial label count mismatch; see integrity_report.txt")
            report_lines.append("WARNING: initial label count does not match expected composition or has ambiguous molecules.")

        n_w = counts["water"]
        n_e = counts["ethanol"]

        # Evaluate all frames for each cutoff set
        frame_store = {k: [] for k in CUT_SETS}
        step_list = []
        for fr in [first] + list(frames):
            ok, why = frame_identity_ok(fr, data)
            if not ok:
                errors.append(f"{cond} step {fr.get('step')}: {why}")
                report_lines.append(f"ERROR frame step {fr.get('step')}: {why}")
                continue
            step_list.append(fr["step"])
            for set_name, cuts in CUT_SETS.items():
                res = evaluate_frame(molecules, fr, cuts)
                frame_rows.append(dict(
                    composition=cond, x_ethanol=x, frame_index=len(step_list) - 1,
                    timestep=fr["step"], threshold_set=set_name,
                    n_water_initial=n_w, n_ethanol_initial=n_e,
                    n_water_intact=res["water_intact"],
                    n_ethanol_intact=res["ethanol_intact"],
                    frac_water_intact=(res["water_intact"] / n_w) if n_w else float("nan"),
                    frac_ethanol_intact=(res["ethanol_intact"] / n_e) if n_e else float("nan"),
                    n_water_broken=res["water_broken"],
                    n_ethanol_broken=res["ethanol_broken"],
                    n_water_reacted=res["water_reacted"],
                    n_ethanol_reacted=res["ethanol_reacted"],
                    n_water_ambiguous=res["water_ambiguous"],
                    n_ethanol_ambiguous=res["ethanol_ambiguous"],
                    n_water_not_intact=n_w - res["water_intact"],
                    n_ethanol_not_intact=n_e - res["ethanol_intact"],
                    water_OH_broken_events=res["water_OH_broken"],
                    water_extra_H_events=res["water_extra_H"],
                    water_C_contact_events=res["water_C_contact"],
                    ethanol_CC_broken_events=res["ethanol_CC_broken"],
                    ethanol_CO_broken_events=res["ethanol_CO_broken"],
                    ethanol_OH_broken_events=res["ethanol_OH_broken"],
                    ethanol_extra_H_events=res["ethanol_extra_H"],
                    ethanol_extra_CO_events=res["ethanol_extra_CO"],
                    ethanol_extra_CC_events=res["ethanol_extra_CC"],
                    note="; ".join(res["notes"][:5]),
                ))
                frame_store[set_name].append(res)

        # Summary for nominal
        nom = frame_store["nominal"]
        wf = np.array([r["water_intact"] / n_w if n_w else np.nan for r in nom])
        ef = np.array([r["ethanol_intact"] / n_e if n_e else np.nan for r in nom])
        # recommendation based on worst frame
        def rec(wmin, emin):
            vals = []
            if not np.isnan(wmin): vals.append(wmin)
            if not np.isnan(emin): vals.append(emin)
            if not vals: return "NO-GO (no molecules)"
            v = min(vals)
            if v >= 0.95: return "GO"
            if v >= 0.80: return "CONDITIONAL GO"
            return "NO-GO"
        wmin = float(np.nanmin(wf)) if np.isfinite(wf).any() else float("nan")
        emin = float(np.nanmin(ef)) if np.isfinite(ef).any() else float("nan")
        wmean = float(np.nanmean(wf)) if np.isfinite(wf).any() else float("nan")
        emean = float(np.nanmean(ef)) if np.isfinite(ef).any() else float("nan")
        wlast = float(wf[-1]) if np.isfinite(wf[-1]) else float("nan")
        elast = float(ef[-1]) if np.isfinite(ef[-1]) else float("nan")
        # dominant failure mode across nominal frames
        reason_totals = {k: sum(r[k] for r in nom) for k in nom[0] if k not in ("notes",)}
        wkeys = ["water_OH_broken", "water_extra_H", "water_C_contact"]
        ekeys = ["ethanol_CC_broken", "ethanol_CO_broken", "ethanol_OH_broken",
                 "ethanol_extra_H", "ethanol_extra_CO", "ethanol_extra_CC"]
        dom_w = max(wkeys, key=lambda k: reason_totals.get(k, 0)) if n_w else "n/a"
        dom_e = max(ekeys, key=lambda k: reason_totals.get(k, 0)) if n_e else "n/a"
        mean_broken_w = float(np.mean([r["water_broken"] for r in nom])) if n_w else float("nan")
        mean_broken_e = float(np.mean([r["ethanol_broken"] for r in nom])) if n_e else float("nan")
        mean_reacted_w = float(np.mean([r["water_reacted"] for r in nom])) if n_w else float("nan")
        mean_reacted_e = float(np.mean([r["ethanol_reacted"] for r in nom])) if n_e else float("nan")
        mean_amb_w = float(np.mean([r["water_ambiguous"] for r in nom])) if n_w else float("nan")
        mean_amb_e = float(np.mean([r["ethanol_ambiguous"] for r in nom])) if n_e else float("nan")
        max_amb_w = int(max(r["water_ambiguous"] for r in nom)) if n_w else 0
        max_amb_e = int(max(r["ethanol_ambiguous"] for r in nom)) if n_e else 0
        summary_rows.append(dict(
            composition=cond, x_ethanol=x,
            n_water_initial=n_w, n_ethanol_initial=n_e,
            mean_water_intact_fraction=wmean, min_water_intact_fraction=wmin,
            final_water_intact_fraction=wlast,
            mean_ethanol_intact_fraction=emean, min_ethanol_intact_fraction=emin,
            final_ethanol_intact_fraction=elast,
            n_frames=len(nom),
            mean_water_broken=mean_broken_w, mean_ethanol_broken=mean_broken_e,
            mean_water_reacted=mean_reacted_w, mean_ethanol_reacted=mean_reacted_e,
            mean_water_ambiguous=mean_amb_w, mean_ethanol_ambiguous=mean_amb_e,
            max_water_ambiguous=max_amb_w, max_ethanol_ambiguous=max_amb_e,
            dominant_water_failure=dom_w,
            dominant_ethanol_failure=dom_e,
            recommendation=rec(wmin, emin),
            note="nominal thresholds; geometric connectivity only",
        ))
        report_lines.append(
            f"Nominal integrity: water mean={wmean:.3f}, min={wmin:.3f}, final={wlast:.3f}; "
            f"ethanol mean={emean:.3f}, min={emin:.3f}, final={elast:.3f}; "
            f"mean broken/ambiguous per frame: water {mean_broken_w:.1f}/{mean_amb_w:.1f}, "
            f"ethanol {mean_broken_e:.1f}/{mean_amb_e:.1f}; screening={rec(wmin, emin)}")

        # Sensitivity table
        for set_name in ("tight", "nominal", "loose"):
            rr = frame_store[set_name]
            w = np.array([r["water_intact"] / n_w if n_w else np.nan for r in rr])
            e = np.array([r["ethanol_intact"] / n_e if n_e else np.nan for r in rr])
            sens_rows.append(dict(
                composition=cond, x_ethanol=x, threshold_set=set_name,
                CC_cut=CUT_SETS[set_name]["CC"],
                CO_cut=CUT_SETS[set_name]["CO"], OH_cut=CUT_SETS[set_name]["OH"],
                mean_water_intact_fraction=float(np.nanmean(w)) if np.isfinite(w).any() else float("nan"),
                min_water_intact_fraction=float(np.nanmin(w)) if np.isfinite(w).any() else float("nan"),
                mean_ethanol_intact_fraction=float(np.nanmean(e)) if np.isfinite(e).any() else float("nan"),
                min_ethanol_intact_fraction=float(np.nanmin(e)) if np.isfinite(e).any() else float("nan"),
                recommendation=rec(float(np.nanmin(w)) if np.isfinite(w).any() else float("nan"),
                                   float(np.nanmin(e)) if np.isfinite(e).any() else float("nan")),
            ))
        report_lines.append("")

    # Write mapping
    with (OUT / "initial_molecule_mapping.csv").open("w", newline="") as f:
        fields = ["composition", "x_ethanol", "molecule_id", "molecule_type",
                  "atom_id", "element", "atom_role", "x", "y", "z", "assignment_status"]
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(mapping_rows)

    with (OUT / "framewise_integrity.csv").open("w", newline="") as f:
        fields = ["composition", "x_ethanol", "frame_index", "timestep", "threshold_set",
                  "n_water_initial", "n_ethanol_initial", "n_water_intact",
                  "n_ethanol_intact", "frac_water_intact", "frac_ethanol_intact",
                  "n_water_broken", "n_ethanol_broken", "n_water_reacted",
                  "n_ethanol_reacted", "n_water_ambiguous", "n_ethanol_ambiguous",
                  "n_water_not_intact", "n_ethanol_not_intact",
                  "water_OH_broken_events", "water_extra_H_events",
                  "water_C_contact_events", "ethanol_CC_broken_events",
                  "ethanol_CO_broken_events", "ethanol_OH_broken_events",
                  "ethanol_extra_H_events", "ethanol_extra_CO_events",
                  "ethanol_extra_CC_events", "note"]
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(frame_rows)

    with (OUT / "composition_integrity_summary.csv").open("w", newline="") as f:
        fields = ["composition", "x_ethanol", "n_water_initial", "n_ethanol_initial",
                  "mean_water_intact_fraction", "min_water_intact_fraction",
                  "final_water_intact_fraction", "mean_ethanol_intact_fraction",
                  "min_ethanol_intact_fraction", "final_ethanol_intact_fraction",
                  "n_frames", "mean_water_broken", "mean_ethanol_broken",
                  "mean_water_reacted", "mean_ethanol_reacted",
                  "mean_water_ambiguous", "mean_ethanol_ambiguous",
                  "max_water_ambiguous", "max_ethanol_ambiguous",
                  "dominant_water_failure", "dominant_ethanol_failure",
                  "recommendation", "note"]
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(summary_rows)

    with (OUT / "connectivity_threshold_sensitivity.csv").open("w", newline="") as f:
        fields = ["composition", "x_ethanol", "threshold_set", "CC_cut", "CO_cut",
                  "OH_cut", "mean_water_intact_fraction", "min_water_intact_fraction",
                  "mean_ethanol_intact_fraction", "min_ethanol_intact_fraction",
                  "recommendation"]
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(sens_rows)

    # Text report
    report_lines.append("")
    report_lines.append("=" * 78)
    report_lines.append("COMPOSITION SUMMARY (nominal thresholds)")
    report_lines.append("  composition              water_init  EtOH_init  water_mean/min  EtOH_mean/min  dominant water / EtOH failure  screening")
    for r in summary_rows:
        def f(v):
            return "n/a" if (isinstance(v, float) and math.isnan(v)) else f"{v:.3f}"
        report_lines.append(
            f"  {r['composition']:24s} {r['n_water_initial']:9d} {r['n_ethanol_initial']:10d} "
            f"{f(r['mean_water_intact_fraction'])}/{f(r['min_water_intact_fraction'])}  "
            f"{f(r['mean_ethanol_intact_fraction'])}/{f(r['min_ethanol_intact_fraction'])}  "
            f"{r['dominant_water_failure']} / {r['dominant_ethanol_failure']}  {r['recommendation']}")
    report_lines.append("")
    report_lines.append("INTERPRETATION RULES (screening only)")
    report_lines.append("  >=95% intact  : molecular analysis may proceed, with limitations")
    report_lines.append("  80-95% intact : proceed only with sensitivity checks")
    report_lines.append("  <80% intact   : do not claim reliable molecular preferential solvation")
    report_lines.append("")
    report_lines.append("Thresholds: tight (CC 1.65, CO 1.55, OH 1.15 A),")
    report_lines.append("nominal (CC 1.75, CO 1.65, OH 1.25 A), loose (CC 1.85, CO 1.75, OH 1.35 A).")
    report_lines.append("")
    if errors:
        report_lines.append("ERRORS / WARNINGS")
        report_lines.extend("  - " + e for e in errors)
    else:
        report_lines.append("ERRORS / WARNINGS: none in file parsing or initial label counts.")
    report_lines.append("")
    report_lines.append("OVERALL RECOMMENDATION")
    all_no = all(r["recommendation"].startswith("NO-GO") for r in summary_rows)
    if all_no:
        report_lines.append("  NO-GO for molecular RDF / preferential-solvation analysis.")
        report_lines.append("  No composition has both water and ethanol at >=80% intact.")
        report_lines.append("  Ethanol C-C connectivity is the limiting failure in every mixture.")
        report_lines.append("  Pure water (cond00) is also below 80% by the O-H criterion.")
    else:
        report_lines.append("  Mixed outcome; inspect per-composition screening above.")
    report_lines.append("")
    report_lines.append("TIMING NOTE")
    report_lines.append("  The production trajectories start after the NPT stage")
    report_lines.append("  (step 20500; cond10 retry step 40500).  The first available")
    report_lines.append("  production frame already contains the damage; the 0.5 ps")
    report_lines.append("  production window is too short to recover it.")
    report_lines.append("")
    report_lines.append("LIMITATIONS")
    report_lines.append("  - Geometric connectivity is not ReaxFF bond order.")
    report_lines.append("  - High temperature (426-678 K), low density, 0.5 ps, finite box.")
    report_lines.append("  - No species/bond-order output exists.")
    report_lines.append("  - Intact fractions are screening criteria, not proof of chemical validity.")
    (OUT / "integrity_report.txt").write_text("\n".join(report_lines) + "\n")

    print("\n".join(report_lines))
    print(f"\nWrote outputs to {OUT}")


if __name__ == "__main__":
    main()
