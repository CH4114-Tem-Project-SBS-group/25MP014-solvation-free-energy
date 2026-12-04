"""Build 11 solvated silica-nanoparticle systems (water/EtOH mixtures) for LAMMPS ReaxFF.

Stage 1 only: packed + smoke-validated systems. No alchemical TI here.

Conditions (mole ratio EtOH:H2O):
  cond00 pure water
  cond01 1:9  cond02 2:8  cond03 3:7  cond04 4:6  cond05 5:5
  cond06 6:4  cond07 7:3  cond08 8:2  cond09 9:1
  cond10 pure EtOH

Solute: silica nanoparticle from 25MP014_silica_np_FULL (Si58 O146 H60, neutral).
Force field (written into decks): multi-element ReaxFF (C,H,O,N,S,Si,Al),
  NOT validated for silica-ethanol solvation. Combined field used for EtOH (C).
Outputs kept local (repo gitignores runs/).
"""
import argparse
from pathlib import Path
import numpy as np
from ase import Atoms
from ase.build import molecule
from ase.io import read, write

REPO = Path(__file__).resolve().parents[2]
NP_DEFAULT = REPO / "downloads" / "25MP014_silica_np_FULL" / "data" / "silica_np_relaxed.data"
FF_DEFAULT = REPO / "downloads" / "forcefields" / "ffield.reax"

SPECORDER = ["Si", "O", "H", "C"]          # atom-type order written to data file
ELEM_MAP = "Si O H C"                      # pair_coeff order MUST match SPECORDER
WATER = molecule("H2O")
ETOH = molecule("CH3CH2OH")

CONDITIONS = [
    ("cond00_water100", 0, 0),  # placeholder, set below
]


def mixture_name(e, w):
    return f"cond_EtOH{e}_H2O{w}"


def get_conditions():
    conds = [("cond00_purewater", 0.0)] + [(f"cond{i:02d}_EtOH{i}H2O{10-i}", i / 10.0) for i in range(1, 10)] + [("cond10_pureEtOH", 1.0)]
    return conds


def pack_solvent(silica, cell, n_ethanol, n_water, rng, min_dist=1.9, margin=1.0, tries=4000):
    comb = silica.copy()
    existing = silica.get_positions().copy()
    # place ethanol first (larger), then water
    for kind, count in (("EtOH", n_ethanol), ("H2O", n_water)):
        proto = ETOH if kind == "EtOH" else WATER
        for _ in range(count):
            for _attempt in range(tries):
                m = proto.copy()
                m.rotate(rng.uniform(0, 2 * np.pi), "x", center="COP")
                m.rotate(rng.uniform(0, 2 * np.pi), "y", center="COP")
                m.rotate(rng.uniform(0, 2 * np.pi), "z", center="COP")
                pos = rng.uniform(margin, cell - margin, 3)
                m.translate(pos - m.get_center_of_mass())
                mp = m.get_positions()
                if mp.min() < margin or mp.max() > cell - margin:
                    continue
                if len(existing):
                    diff = mp[:, None, :] - existing[None, :, :]
                    if np.sqrt((diff ** 2).sum(-1)).min() < min_dist:
                        continue
                existing = np.vstack([existing, mp])
                comb += m
                break
            else:
                raise RuntimeError(f"packing failed for {kind}; reduce count or enlarge cell")
    return comb


def center_silica(np_path, cell):
    sil = read(str(np_path), format="lammps-data", atom_style="charge")
    pos = sil.get_positions()
    pos = pos - pos.mean(axis=0) + cell / 2.0
    sil = Atoms(symbols=sil.get_chemical_symbols(), positions=pos, cell=[cell, cell, cell], pbc=True)
    return sil


def write_data(atoms, path):
    if "type" in atoms.arrays:
        del atoms.arrays["type"]
    atoms.set_initial_charges(np.zeros(len(atoms)))
    write(str(path), atoms, format="lammps-data", atom_style="charge", specorder=SPECORDER, masses=True)


def input_deck(data_name, ffield_name, tag):
    return f"""# Solvated silica NP - {tag} - smoke test (Stage 1). NOT a free-energy run.
units real
atom_style charge
boundary p p p
read_data {data_name}
pair_style reaxff NULL
pair_coeff * * {ffield_name} {ELEM_MAP}
neighbor 2.0 bin
neigh_modify every 10 delay 0 check yes
fix qeq all qeq/reaxff 1 0.0 10.0 1.0e-6 reaxff
timestep 0.1
thermo 100
thermo_style custom step temp press pe ke etotal density
min_style cg
minimize 1.0e-4 1.0e-6 2000 20000
velocity all create 300.0 12345 mom yes rot yes dist gaussian
fix nvt all nvt temp 300.0 300.0 100.0
dump trj all custom 5 {tag}.lammpstrj id type element x y z
dump_modify trj element Si O H C
run 10
write_data {tag}.final.data
print "SMOKE_OK {tag}"
"""


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--np-data", default=str(NP_DEFAULT))
    ap.add_argument("--ffield", default=str(FF_DEFAULT))
    ap.add_argument("--out", default=str(REPO / "simulations" / "silica" / "runs" / "conditions"))
    ap.add_argument("--cell", type=float, default=34.0, help="cubic box edge (Angstrom)")
    ap.add_argument("--n-solvent", type=int, default=100, help="total solvent molecules per system")
    ap.add_argument("--seed", type=int, default=20261203)
    args = ap.parse_args()

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(args.seed)

    silica = center_silica(args.np_data, args.cell)

    print(f"silica: {len(silica)} atoms {silica.get_chemical_formula()}")
    print(f"cell={args.cell} A, n_solvent={args.n_solvent}, ffield={args.ffield}")
    print(f"{'condition':22s} nEtOH nH2O  totalAtoms  file")

    summary = []
    for name, frac in get_conditions():
        n_e = int(round(frac * args.n_solvent))
        n_w = args.n_solvent - n_e
        # local rng per condition for reproducibility independent of order
        c_rng = np.random.default_rng(args.seed + abs(hash(name)) % (2**31))
        comb = pack_solvent(silica, args.cell, n_e, n_w, c_rng)
        run_dir = out / name
        run_dir.mkdir(parents=True, exist_ok=True)
        data_name = f"{name}.data"
        write_data(comb, run_dir / data_name)
        ffield_local = run_dir / "ffield.reax"
        # copy ffield so each deck is self-contained + portable
        ffield_local.write_bytes(Path(args.ffield).read_bytes())
        (run_dir / f"in.{name}").write_text(input_deck(data_name, "ffield.reax", name))
        (run_dir / "run_smoke.sh").write_text(
            "#!/bin/sh\nset -eu\nLMP=${LMP:-lmp_mpi}\nNP=${NP:-4}\n"
            f'if [ "${{LMP##*_}}" = mpi ] || [ "$LMP" = lmp_mpi ]; then mpirun -np $NP "$LMP" -in in.{name} -log smoke.log; '
            f'else "$LMP" -in in.{name} -log smoke.log; fi\n'
        )
        total = len(comb)
        print(f"{name:22s} {n_e:5d} {n_w:5d} {total:10d}  {run_dir/data_name}")
        summary.append((name, n_e, n_w, total))

    print("\nBuilt", len(summary), "conditions in", out)


if __name__ == "__main__":
    main()
