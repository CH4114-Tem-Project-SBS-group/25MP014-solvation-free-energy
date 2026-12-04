# Scripts (canonical copies)

| File | Purpose | Status |
| --- | --- | --- |
| `build_solvated.py` | Pack 11 water/EtOH mixtures around silica NP; emit LAMMPS data + decks | works |
| `run_remaining.sh` | Sequential cond02–cond10 Stage-A runs (min + 20k NPT + 5k NVT, 10 ranks) | ACTIVE (also at `../runs/conditions/`) |
| `build_ti_decks.py` | Generate 11×21 Stage-B classical TI decks | **scaffold / unvalidated / needs validated FF** |

Originals remain in place (`../build_solvated.py`, `../stageB_classical_TI/`). These copies are the structured reference; `run_remaining.sh` was **copied, not moved**, because it was executing at the time.

See `../../../SIMULATION_MANIFEST.md` for full structure, commands and honest status.
