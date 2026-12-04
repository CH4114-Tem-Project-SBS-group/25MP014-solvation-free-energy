# Simulation script manifest (structured)

Project: `25MP014` — solvation free energy. Local clone only; repo is view-only.

## Directory structure

```
25MP014-solvation-free-energy/
├── SINP .py                         # original upstream builder (input, kept in place)
├── simulations/
│   └── silica/
│       ├── README.md                # workflow description (upstream)
│       ├── SINP .py                 # builder script (upstream)
│       ├── SiO2-Cristobalite.cif    # input crystal
│       ├── ffield.reax.SiOH         # Si/O/H ReaxFF (upstream)
│       ├── build_solvated.py        # builds 11 water/EtOH systems (original location)
│       ├── stageB_classical_TI/
│       │   ├── README.md            # Stage-B honest scaffold notes
│       │   └── build_ti_decks.py    # 11 x 21 TI deck generator (scaffold)
│       ├── scripts/                 # CANONICAL copies of all run scripts
│       │   ├── build_solvated.py
│       │   ├── build_ti_decks.py
│       │   ├── run_remaining.sh
│       │   └── README.md
│       └── runs/                    # ALL run outputs (git-ignored)
│           ├── smoke/               # initial SINP .py smoke test
│           └── conditions/
│               ├── cond00_purewater/ ... cond10_pureEtOH/   # packed systems + logs + traj
│               └── run_remaining.sh # ACTIVE runner (copied to scripts/)
├── analysis/
│   ├── analyze_cond00.py            # original reproducible analysis
│   └── scripts/
│       └── analyze_cond00.py        # canonical copy (accepts <log> <dump> <tag>)
└── results/                         # JSON/CSV/PNG artefacts (git-ignored contents)
```

## Script inventory

| Script | Purpose | Key inputs | Outputs |
| --- | --- | --- | --- |
| `simulations/silica/scripts/build_solvated.py` | Pack 11 water/EtOH mixtures around the silica NP; write LAMMPS data + decks | silica NP `.data`, combined `ffield.reax` | `runs/conditions/condNN/condNN*.data`, `in.*` |
| `simulations/silica/scripts/run_remaining.sh` | Sequentially run cond02–cond10 (min → 20k NPT → 5k NVT, 10 ranks) | per-condition `.data`, `ffield.reax` | `autoconv.log`, `<cond>.lammpstrj`, `<cond>.final.data` |
| `simulations/silica/scripts/build_ti_decks.py` | Generate 11×21 = 231 Stage-B classical TI decks (**scaffold, unvalidated**) | validated classical FF, converged data | `ti_decks/condNN/lam_x/in.ti` |
| `analysis/scripts/analyze_cond00.py` | Reproducible analysis: structure + RDF + block stats; args `<log> <dump> <tag>` | LAMMPS log + `.lammpstrj` | `results/<tag>_analysis.json`, `_rdf.csv`, `_rdf.png` |

## Run commands

```bash
# environment
uv sync                      # pyproject.toml + uv.lock

# build the 11 solvated systems (if needed)
uv run python simulations/silica/scripts/build_solvated.py

# cond02–cond10 Stage-A batch (10 ranks)
bash simulations/silica/scripts/run_remaining.sh

# analysis (example)
uv run python analysis/scripts/analyze_cond00.py \
  simulations/silica/runs/conditions/cond01_EtOH1H2O9/cond01_longer.log \
  simulations/silica/runs/conditions/cond01_EtOH1H2O9/cond01_longer.lammpstrj \
  cond01_longer
```

## Status (honest)

- cond00, cond01: runs `rc=0`, **0 ERROR**, analysis produced, **NOT converged**; cond01 packing not density-matched.
- cond02–cond10: launched sequentially in background; **not** yet verified.
- Force field: combined C+Si+O+H ReaxFF, **NOT validated** for silica–water/ethanol.
- Stage B TI: **scaffold only**, no free energy produced.
- GPU: not usable (this LAMMPS build has no KOKKOS-GPU); full power = 10-core CPU.

## Notes

- `runs/`, `*.log`, `*.lammpstrj`, `*.data`, `*.restart` are git-ignored by design.
- Originals were **copied**, not moved, while `run_remaining.sh` is executing.
