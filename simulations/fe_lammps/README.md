# 25MP014 — Solvation free energy of a silica nanoparticle in water/ethanol (LAMMPS)

One LAMMPS input, `fe_silica_solvation.lmp`, runs the whole project for one solvent
composition:

1. **build**: inserts SPC/E water and TraPPE ethanol around the rigid ClayFF silica
   nanoparticle, compresses, equilibrates at NPT (300 K, 1 atm, with the rigid-particle
   virial removed from the pressure), fixes the volume at the NPT average;
2. **alchemical decoupling**: 33 λ windows at constant volume, sampling eight
   `compute fep` perturbations per window, so TI, BAR and FEP come from one run;
3. **vacuum reference**: the particle's own (rigid) k-space energy, needed to
   remove particle–particle terms from the charge leg;
4. writes `DONE comp N`.

It runs from a fresh directory, resumes by itself from checkpoints, and can be
split into independent chains of windows to run on several machines in parallel.

Python helpers in `analysis/` turn the output into free energies, the
electrostatic / van der Waals decomposition, order parameters and the
preferential-solvation analysis that the README's Advanced Challenge asks for.

---

## 1. Model

| Component | Model | Parameters |
|---|---|---|
| Solute | hydroxylated amorphous SiO₂ nanoparticle, **Si₅₈O₁₄₆H₆₀**, radius 10.4 Å, 60 silanols (≈4.4 OH nm⁻²), structure from release `v0.1-silica-np` (ReaxFF melt–quench + relaxation) | **ClayFF** (Cygan et al., *J. Phys. Chem. B* 108, 1255 (2004)): Si +2.100 e, bridging O −1.050 e, silanol O −0.950 e, silanol H +0.425 e; LJ ε/σ as in the input; net charge 0 |
| Water | **SPC/E**, rigid (SHAKE) | O −0.8476 e, H +0.4238 e, ε 0.1553 kcal/mol, σ 3.166 Å |
| Ethanol | **TraPPE-UA** (Chen, Potoff & Siepmann, *J. Phys. Chem. B* 105, 3093 (2001)), O–H constrained | CH₃ 98 K / 3.75 Å, CH₂ 46 K / 3.95 Å (+0.265 e), O 93 K / 3.02 Å (−0.700 e), H +0.435 e; TraPPE bends and torsion |
| Mixing | Lorentz–Berthelot | |
| Long range | PPPM, g_ewald 0.30 Å⁻¹, mesh ≈ 0.9 Å (fixed, so vacuum and solution use the same Ewald sum); 10 Å cut-off; LJ tail correction | |

**The particle is rigid and fixed at the box centre.** This is the Ben-Naim standard
state: the solvation free energy is the reversible work of coupling the particle,
held at a fixed position, to the solvent. No translational or rotational correction
is needed, and nothing inside the particle changes along the path.

**Why not ReaxFF?** The earlier workflow used ReaxFF. LAMMPS cannot scale ReaxFF
interactions alchemically, and that setup had other problems: only 100 solvent
molecules in a 34 Å box (about 0.33 g/cm³, a vapour), 425–680 K temperature
drift, and the silica network falling apart. A free energy needs a
non-reactive force field whose particle–solvent terms can be switched off
smoothly. That is the ClayFF / SPC/E / TraPPE combination here.

## 2. Thermodynamic path

```
 particle in solution, fully coupled                       particle decoupled (ideal gas, fixed position)
 λq = 1, λvdW = 1  ──charges off──►  λq = 0, λvdW = 1  ──soft-core LJ off──►  λq = 0, λvdW = 0
        windows w = 0..12 (chain "q")                windows w = 13..32 (chains "v1" = 13..22, "v2" = 23..32)
```

| Windows | State | Notes |
|---|---|---|
| w = 0, 1, 2 | λq = 1, λvdW = 1 | fully coupled; trajectory written every 0.8 ps (240 ps) for the structural analysis |
| w = 3 … 12 | λq = 0.9, 0.8, …, 0.0 | particle charges scaled; LJ on |
| w = 13 … 32 | λvdW = ((20 − j)/20)^1.5, j = 1 … 20 | soft-core LJ (n = 1, α = 0.5), dense near λvdW = 0, where the cavity forms |

Each window runs 80 ps (2 fs steps): 16 ps equilibration, then 64 ps of sampling
every 0.4 ps (160 samples). Only **particle–solvent** interactions are switched. Particle–particle
pairs are excluded from the neighbour list (rigid body), and the particle's
remaining k-space self-energy, which scales as λq², is measured in vacuum at the end
(`PARAM Cvac`) and subtracted by the analysis.

    ΔG_solv = ΔG_elec + ΔG_vdW,   ΔG_elec = ∫₀¹⟨∂U/∂λq⟩ dλq (λvdW = 1),   ΔG_vdW = ∫₀¹⟨∂U/∂λvdW⟩ dλvdW (λq = 0)

Negative means favourable. The analysis reports TI (trapezoid and PCHIP spline),
BAR between neighbouring windows, and forward and backward FEP. Errors use the
autocorrelation time of each time series (TI) or a block bootstrap (BAR).

## 3. Files

```
simulations/fe_lammps/
├── fe_silica_solvation.lmp      THE input: build → equilibrate → 33 λ windows → vacuum → DONE
├── inputs/
│   ├── silica_np_clayff.data    nanoparticle with ClayFF types/charges, centred at the origin
│   ├── silica_np_relaxed_reaxff.data   source structure (release v0.1-silica-np)
│   ├── water_spce.mol           SPC/E molecule template
│   └── ethanol_trappe.mol       TraPPE-UA ethanol molecule template
├── tools/
│   ├── prepare_np_clayff.py     regenerates silica_np_clayff.data from the ReaxFF structure
│   ├── run_comp.sh              idempotent runner: fresh start / resume from newest checkpoint / exit if DONE
│   ├── run_chain.sh             runs chain q or v of one composition (parallel use)
│   ├── trim_outputs.py, rstep.lmp, pin_rank.sh    resume and CPU-pinning helpers
│   └── queue/                   systemd-user queue (one lane per CPU group, survives reboots)
└── analysis/
    ├── fe_analysis.py           free energies, decomposition, errors, convergence, figures
    ├── structure_analysis.py    RDFs, shell composition, KB integrals, H-bonds, orientation, order
    └── summarize.py             cross-composition tables, ideal-mixing test, summary figures
```

## 4. Running

Requirements: LAMMPS with MOLECULE, KSPACE, RIGID, FEP (tested with the
30 Sep 2026 release; OPENMP optional) and MPI. Python ≥ 3.10 with numpy, scipy and
matplotlib for the analysis.

### One composition, start to finish

```bash
mkdir -p runs/fe_lammps/cond03 && cd runs/fe_lammps/cond03
mpirun -np 8 lmp -in ../../../simulations/fe_lammps/fe_silica_solvation.lmp \
       -var comp 3 -var inp ../../../simulations/fe_lammps/inputs
```

`comp` = 0 … 10 sets x_EtOH = comp/10 (0 = pure water, 10 = pure ethanol). Each
composition is about 3 ns of MD in total: 40 Å box, 2 600–6 000 atoms. On 8
cores of one Ryzen 9950X CCD that is about 1.5–4 h.

### With automatic resume (recommended)

```bash
cd runs/fe_lammps/cond03
NP=8 LMP_SUFFIX=omp ../../../simulations/fe_lammps/tools/run_comp.sh 3
```

Run the same command again after a crash or reboot. It finds the newest readable
`restart.job.a/b`, removes output written after it, and continues. A finished run
(`DONE` in `log.lammps`) exits at once.

### Three chains per composition in parallel (what was used here)

```bash
mkdir -p cond03/q cond03/v1 cond03/v2
T=../../../../simulations/fe_lammps/tools/run_chain.sh
(cd cond03/q  && NP=4 CPUSET=0-3   $T 3 q) &
(cd cond03/v1 && NP=4 CPUSET=4-7   $T 3 v 13 22) &
(cd cond03/v2 && NP=4 CPUSET=8-11  $T 3 v 23 32) &
```

Chain `q` builds and equilibrates (stage A) and runs windows 0–12. Chains `v1` and
`v2` wait for `q/stageA.data`, add 20 ps of equilibration at their first λ, and run
windows 13–22 and 23–32. `tools/queue/queue.sh` runs a list of such jobs as systemd
user units, one lane per CPU group (see `runs/fe_lammps/jobs_chains.conf`). The
campaign here used 4 lanes × 4 cores on a Ryzen 9 9950X (cond00–05) and
2 lanes × 10 cores on a dual Xeon 4316 (cond06–10).

### Useful variables (`-var name value`)

`Ltgt` box edge for sizing (40 Å) · `Nw` steps per window (40 000) · `Neq` equilibration
steps per window (8 000) · `Nq`, `Nv`, `pv` λ schedule (10, 20, 1.5) · `Ns` coupled
windows (3) · `nsamp` sampling interval (200) · `wfirst` / `wmax` window range of this
run · `T`, `P` (300 K, 1 atm).

## 5. Outputs (per run directory)

| File | Content |
|---|---|
| `log.lammps` | thermo output; `PARAM` lines (molecule numbers, NPT box, k-space mesh, `Cvac`); `WINDOW` / `DONE` markers |
| `stageA.data` | equilibrated system at the NPT-average volume (restart point for chain `v`) |
| `fep_wNN.dat` | window NN: first line `# w … lq … lqp … lqn … lqh … lql … lv … lvp … lvn … lvh … lvl …` (states of this window and its perturbations), then `step dU_q_prev dU_q_next dU_q_hi dU_q_lo dU_v_prev dU_v_next dU_v_hi dU_v_lo pe temp`. Each dU = U(perturbed) − U(current) in kcal/mol, including the rigid particle's k-space term, which the analysis removes with `Cvac` |
| `traj.lammpstrj` | coupled-state trajectory (windows 0–2, every 0.8 ps): `id mol type x y z`; particle types 1–4, OW 5, HW 6, CH₃ 7, CH₂ 8, O 9, H 10 |
| `vacuum.dat` | E(λq = 1), E(λq = 0) and Cvac of the rigid particle alone, same box and PPPM |

## 6. Analysis

```bash
cd runs/fe_lammps
python ../../simulations/fe_lammps/analysis/fe_analysis.py        .  analysis
python ../../simulations/fe_lammps/analysis/structure_analysis.py .  analysis
python ../../simulations/fe_lammps/analysis/summarize.py             analysis
```

`fe_analysis.py` and `structure_analysis.py` accept a composition directory laid out
either flat (`condNN/fep_w*.dat`) or as chains (`condNN/q`, `condNN/v`).

| Output | Content |
|---|---|
| `fe_summary.csv` | per composition: ΔG_elec, ΔG_vdW, ΔG_solv (TI ± σ), BAR, FEP forward/backward, spline TI, ⟨E_coul⟩ particle–solvent at λ = 1, linear-response ratio ΔG_elec/⟨E_coul⟩, kJ/mol columns |
| `fe_windows.csv`, `fe_pairs.csv` | ⟨∂U/∂λ⟩ per window with statistical inefficiency; per-pair BAR/FEP and σ(ΔU)/kT overlap diagnostics |
| `fe_TI_curves.png`, `fe_vs_composition.png`, `fe_convergence.png` | TI integrands, ΔG vs x_EtOH, first/last-fraction convergence |
| `condNN_structure.json/png`, `condNN_rdf.csv`, `condNN_proximal.csv`, `condNN_radial.csv` | Si–O(water), Si–O(ethanol), silanol RDFs; proximal distributions; local x_EtOH(d); KB running integrals |
| `summary.csv`, `summary.md`, `ideal_mixing.json`, `summary_main.png`, `summary_order.png` | all compositions together; ideal-mixing test; H-bond partition; order parameters |

**Preferential solvation (Advanced Challenge).** The first shell is defined in two
ways:
- **A, proximal:** solvent O within the first minimum of the distance-to-surface
  distribution.
- **B, Si–O RDF:** solvent O within the first minimum of the Si–O(solvent) RDF, as
  the challenge text asks.

x_EtOH^shell is compared with the bulk composition, measured in the same frames for
molecules more than 10 Å from the surface: Δx = x_shell − x_bulk.

The ideal-mixing test compares the data with two models:
- **No preference:** x_shell = x_bulk.
- **Composition-independent selectivity:** x_shell = K·x_b / (1 + (K − 1)·x_b).

A trend of ln S with x_b, where S = [x_s/(1 − x_s)]/[x_b/(1 − x_b)], means
non-ideal behaviour. Kirkwood–Buff integrals G_NP,W and G_NP,E come from radial
densities about the particle centre with the Ganguly–van der Vegt finite-size
correction. ν = ρ_E(G_NE − G_NW) is the preferential-binding coefficient.

## 7. Validation and limits

- **Force-field check:** pure TraPPE ethanol with exactly these settings (10 Å, tail,
  PPPM, Lorentz–Berthelot) gives 0.782 g/cm³ at 300 K and 1 atm (200 ps NPT, 400
  molecules). The published TraPPE-UA MD value is 0.7835 g/cm³ at 298 K and
  experiment is 0.785 g/cm³. SPC/E water gives ≈0.99 g/cm³. Bulk solvent densities far
  from the particle are printed by `structure_analysis.py`.
- **NPT with a rigid solute:** `fix npt … dilate partial` with a frozen particle heated
  the solvent by 20–40 K and over-expanded the box. Stage A therefore uses a Berendsen
  barostat on the solvent with the Nosé–Hoover thermostat. The rigid particle's atoms
  are held by a constraint, so their Σ r·F term (+40–170 atm) is removed from the
  virial. The log reports `PARAM dPnp` and the true solvent pressure ⟨P_true⟩ over the
  averaging window.
- The force field is a standard, transferable combination. ClayFF silanol–ethanol
  cross terms come from Lorentz–Berthelot mixing and were not fitted to experiment,
  so absolute ΔG values are model values. The trends with composition and the
  decomposition are the robust result.
- 64 ps of sampling per window was chosen to finish the campaign in one night. The
  convergence plots (first vs last part of every window) and the TI/BAR agreement
  show whether that was enough. The script can be extended by raising `Nw`.
- The static dielectric constant from 300 ps of dipole fluctuations is only a rough
  indicator.
