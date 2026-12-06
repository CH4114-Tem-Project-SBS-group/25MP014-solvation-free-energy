#!/usr/bin/env python3
"""Convert the ReaxFF-relaxed silica nanoparticle into a ClayFF LAMMPS data file.

Input : silica_np_relaxed.data  (release v0.1-silica-np, atom_style charge,
        types 1=Si 2=O 3=H, 264 atoms Si58 O146 H60)
Output: silica_np_clayff.data   (atom_style full, NP centred on the origin,
        10 atom types / 4 bond / 3 angle / 1 dihedral types declared so that
        water and ethanol can be inserted by fe_silica_solvation.lmp)

ClayFF (Cygan, Liang, Kalinichev, J. Phys. Chem. B 108, 1255 (2004)) types:
    st  Si               q = +2.100
    ob  bridging O       q = -1.050   (O bonded to 2 Si)
    oh  hydroxyl O       q = -0.950   (O bonded to 1 Si + 1 H)
    ho  hydroxyl H       q = +0.425
The particle is held rigid (frozen) in the free-energy workflow, so no
intra-particle bonds are needed; the script refuses any other coordination.

usage: python prepare_np_clayff.py silica_np_relaxed.data silica_np_clayff.data
"""
import sys
from collections import Counter

import numpy as np

SI_O_CUT = 2.0   # A, Si-O bond
O_H_CUT = 1.25   # A, O-H bond

TYPES = [  # id, name, mass  (types 5-10 are filled by the LAMMPS script)
    (1, "Si_st", 28.0855), (2, "O_ob", 15.9994), (3, "O_oh", 15.9994), (4, "H_ho", 1.008),
    (5, "OW_spce", 15.9994), (6, "HW_spce", 1.008),
    (7, "CH3_trappe", 15.035), (8, "CH2_trappe", 14.027), (9, "OE_trappe", 15.999),
    (10, "HE_trappe", 1.008),
]
CHARGE = {1: 2.100, 2: -1.050, 3: -0.950, 4: 0.425}


def read_reax_data(path):
    lines = open(path).read().splitlines()
    nat = int(next(l for l in lines if l.strip().endswith("atoms")).split()[0])
    start = next(i for i, l in enumerate(lines) if l.startswith("Atoms")) + 2
    rows = [lines[i].split() for i in range(start, start + nat)]
    ids = np.array([int(r[0]) for r in rows])
    typ = np.array([int(r[1]) for r in rows])
    pos = np.array([[float(v) for v in r[3:6]] for r in rows])
    order = np.argsort(ids)
    return typ[order], pos[order]


def main(src, dst):
    typ, pos = read_reax_data(src)
    si, ox, hy = (np.where(typ == k)[0] for k in (1, 2, 3))
    dist = lambda a, b: np.linalg.norm(pos[a][:, None] - pos[b][None], axis=-1)
    d_sio, d_oh = dist(si, ox), dist(ox, hy)

    si_cn = (d_sio < SI_O_CUT).sum(1)
    o_nsi = (d_sio < SI_O_CUT).sum(0)
    o_nh = (d_oh < O_H_CUT).sum(1)
    h_no = (d_oh < O_H_CUT).sum(0)
    if not (si_cn == 4).all():
        sys.exit(f"Si coordination not all 4: {Counter(si_cn)}")
    if not (h_no == 1).all():
        sys.exit(f"every H must bond exactly one O: {Counter(h_no)}")
    new = np.zeros(len(typ), int)
    new[si] = 1
    new[hy] = 4
    for k, i in enumerate(ox):
        if o_nsi[k] == 2 and o_nh[k] == 0:
            new[i] = 2
        elif o_nsi[k] == 1 and o_nh[k] == 1:
            new[i] = 3
        else:
            sys.exit(f"unsupported O environment (nSi={o_nsi[k]}, nH={o_nh[k]})")
    q = np.array([CHARGE[t] for t in new])
    if abs(q.sum()) > 1e-8:
        sys.exit(f"ClayFF charges are not neutral: {q.sum():+.6f} e")

    masses = {t: m for t, _, m in TYPES}
    com = (pos * np.array([masses[t] for t in new])[:, None]).sum(0) / sum(masses[t] for t in new)
    pos = pos - com
    rmax = np.linalg.norm(pos, axis=1).max()
    half = 30.0
    with open(dst, "w") as f:
        f.write("Hydroxylated amorphous SiO2 nanoparticle (ClayFF), 25MP014, centred at origin\n\n")
        f.write(f"{len(new)} atoms\n10 atom types\n0 bonds\n4 bond types\n0 angles\n3 angle types\n")
        f.write("0 dihedrals\n1 dihedral types\n\n")
        for ax in "xyz":
            f.write(f"{-half:.6f} {half:.6f} {ax}lo {ax}hi\n")
        f.write("\nMasses\n\n")
        for t, name, m in TYPES:
            f.write(f"{t} {m} # {name}\n")
        f.write("\nAtoms # full\n\n")
        for i, (t, qq, p) in enumerate(zip(new, q, pos), 1):
            f.write(f"{i} 1 {t} {qq:.6f} {p[0]:.6f} {p[1]:.6f} {p[2]:.6f}\n")
    c = Counter(new)
    print(f"wrote {dst}: {len(new)} atoms  Si={c[1]} ob={c[2]} oh={c[3]} ho={c[4]}  "
          f"net q={q.sum():+.2e}  r_max={rmax:.2f} A  "
          f"silanol density={c[3] / (4 * np.pi * (rmax / 10) ** 2):.2f} OH/nm^2")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
