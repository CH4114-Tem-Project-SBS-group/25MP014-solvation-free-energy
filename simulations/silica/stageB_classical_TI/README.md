# Stage B — classical-force-field thermodynamic integration (SCAFFOLD, UNVALIDATED)

**Status: not runnable end-to-end yet.** This is an honest scaffold, not validated science.

## Goal
Solvation free energy of the silica nanoparticle (Si₅₈O₁₄₆H₆₀) in **11** water/EtOH
mixtures, using **λ = 21** windows per mixture → **11 × 21 = 231 runs**, plus
thermal properties. Free energy per condition = ∫₀¹ ⟨dU/dλ⟩ dλ (TI), cross-checked
with BAR/MBAR; block-averaged uncertainty + convergence checks.

## Why classical FF here (not ReaxFF)
ReaxFF (reactive, bond-order, `qeq`-equilibrated) does not expose clean per-pair
λ-scaling of **solute↔solvent only**, so alchemical TI is not natively reliable.
Clean separable interactions require a **classical** force field. (Stage A used
ReaxFF for equilibration + thermal properties; that is separate.)

## Required inputs (NOT provided/validated)
- `FF_COMBINED` : a validated combined classical force field for
  **Si / O(silica) / H(silica hydroxyl) / O(water) / H(water) / C / O(EtOH) / H(EtOH)**
  (e.g. ClayFF silica + SPC/E or TIP3P water + OPLS-AA ethanol + cross-terms /
  combining rules), in LAMMPS-readable form.
- `SYSTEM_DATA` : density-matched, equilibrated (Stage A) LAMMPS `.data` per mixture.
- Stage A convergence + potential validation **before trusting results**.

## λ-scaling contract
Scale **solute↔solvent** coupling only; leave solute–solute and solvent–solvent fixed.
Both electrostatic and van-der-Waals parts scale with λ. λ ∈ {0.0, 0.05, …, 1.0}
(21 windows). Solute = silica NP atoms; solvent = all other atoms.

## Pipeline per (mixture × λ) run
equilibrate (NVT/NPT) → production → dump `dU/dλ` → thermal →
TI ∫⟨dU/dλ⟩ + BAR/MBAR → per-condition result + error → convergence check.

## Concrete first executable step
Pin down `FF_COMBINED` + provide a converged `SYSTEM_DATA`, then generate the
231 decks with `build_ti_decks.py`, smoke-test λ=0.0/λ=1.0, and only then run
production. Until then **no free-energy numbers are produced.**
