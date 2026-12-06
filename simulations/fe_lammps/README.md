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
    ├── summarize.py             cross-composition tables and the ideal-mixing test
    └── make_figures.py          final figures (fig1–fig8) and report.pdf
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
python ../../simulations/fe_lammps/analysis/make_figures.py          analysis   # figures + report.pdf
```

`fe_analysis.py` and `structure_analysis.py` accept a composition directory laid out
either flat (`condNN/fep_w*.dat`) or as chains (`condNN/q`, `condNN/v`).

| Output | Content |
|---|---|
| `fe_summary.csv` | per composition: ΔG_elec, ΔG_vdW, ΔG_solv (TI ± σ), BAR, FEP forward/backward, spline TI, ⟨E_coul⟩ particle–solvent at λ = 1, linear-response ratio ΔG_elec/⟨E_coul⟩, kJ/mol columns |
| `fe_windows.csv`, `fe_pairs.csv` | ⟨∂U/∂λ⟩ per window with statistical inefficiency; per-pair BAR/FEP and σ(ΔU)/kT overlap diagnostics |
| `condNN_structure.json/png`, `condNN_rdf.csv`, `condNN_proximal.csv`, `condNN_radial.csv` | Si–O(water), Si–O(ethanol), silanol RDFs; proximal distributions; local x_EtOH(d); KB running integrals |
| `summary.csv`, `summary.md`, `ideal_mixing.json` | all compositions together; ideal-mixing test (constant-selectivity fit) |
| `figures/fig1…fig8` (.png, .pdf), `report.pdf` | ΔG vs composition; TI integrands (overlay and per composition); estimator agreement and convergence; preferential solvation (shell vs bulk, Δx, local x(d), Kirkwood–Buff); Si–O RDFs and proximal distributions; silanol H-bonds, water order, orientation; electrostatic linear-response analysis. `report.pdf` also holds the summary tables |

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

## 8. Results of the campaign (7 Dec 2026)

11 compositions × 33 windows × 80 ps (total ≈ 33 ns), 300 K, NPT volume at 1 atm.
Free energies in kcal/mol (× 4.184 for kJ/mol). Errors are statistical 1σ; see the
notes below for the realistic uncertainty.

| x_EtOH | ΔG_elec | ΔG_vdW | ΔG_solv (TI) | ΔG_solv (BAR) | ΔG_solv (2nd half) | x_bulk | x_shell | Δx_EtOH |
|---|---|---|---|---|---|---|---|---|
| 0.0 | −183.3 ± 0.9 | +15.8 ± 1.0 | −167.4 ± 1.4 | −166.2 ± 0.8 | −167.6 | 0 | 0 | – |
| 0.1 | −152.8 ± 1.0 | −16.1 ± 1.0 | −168.9 ± 1.4 | −168.1 ± 0.8 | −171.2 | 0.085 | 0.158 | +0.073 ± 0.005 |
| 0.2 | −150.6 ± 1.0 | −23.9 ± 0.8 | −174.5 ± 1.2 | −172.8 ± 0.7 | −172.8 | 0.194 | 0.235 | +0.041 ± 0.004 |
| 0.3 | −136.0 ± 1.3 | −20.1 ± 0.8 | −156.1 ± 1.5 | −154.4 ± 0.9 | −153.1 | 0.292 | 0.313 | +0.021 ± 0.009 |
| 0.4 | −138.9 ± 1.3 | −22.7 ± 0.9 | −161.7 ± 1.6 | −160.9 ± 0.9 | −157.4 | 0.391 | 0.327 | −0.064 ± 0.004 |
| 0.5 | −127.7 ± 1.3 | −27.5 ± 0.9 | −155.2 ± 1.5 | −154.7 ± 0.9 | −151.8 | 0.521 | 0.381 | −0.140 ± 0.005 |
| 0.6 | −123.4 ± 1.9 | −22.3 ± 0.8 | −145.7 ± 2.1 | −144.8 ± 0.9 | −144.9 | 0.602 | 0.543 | −0.059 ± 0.010 |
| 0.7 | −121.5 ± 1.8 | −21.6 ± 0.8 | −143.0 ± 2.0 | −142.9 ± 1.0 | −139.4 | 0.680 | 0.669 | −0.011 ± 0.009 |
| 0.8 | −113.9 ± 1.7 | −23.5 ± 0.7 | −137.4 ± 1.8 | −136.4 ± 1.1 | −133.9 | 0.798 | 0.745 | −0.053 ± 0.009 |
| 0.9 | −111.8 ± 1.2 | −23.9 ± 2.0 | −135.8 ± 2.4 | −135.4 ± 1.2 | −130.1 | 0.897 | 0.859 | −0.038 ± 0.003 |
| 1.0 | −103.5 ± 0.9 | −20.7 ± 0.7 | −124.2 ± 1.1 | −123.6 ± 0.6 | −122.3 | 1 | 1 | – |

(x_shell and Δx use shell definition A, the proximal minimum. Shell B, from the Si–O
RDF, gives the same sign pattern; see `analysis/summary.csv`.)

**Main findings**

1. **Water solvates the hydroxylated silica best.** ΔG_solv rises by about 45 kcal/mol,
   from −167 kcal/mol in water to −124 kcal/mol in ethanol. The change is mostly
   electrostatic: ΔG_elec goes from −183 to −104 kcal/mol, following solvent polarity.
2. **The cavity term flips with a little ethanol.** In pure water ΔG_vdW is positive
   (+16 kcal/mol): opening a 2 nm cavity in water costs more than the dispersion
   attraction returns. With 10 % ethanol or more it is −16 to −28 kcal/mol.
3. **The electrostatic response is strongly non-linear.** ΔG_elec/⟨E_coul⟩ is
   0.28–0.36 instead of the linear-response value 0.5. The solvent near the charged
   silanol surface saturates.
4. **Preferential solvation is not ideal.** The first shell is ethanol-rich at
   x_EtOH ≤ 0.3 (Δx up to +0.07) and water-rich at x_EtOH ≥ 0.4 (Δx −0.01 to −0.14).
   A single composition-independent selectivity cannot describe this:
   K = 0.79 ± 0.01, χ² = 868 for 8 dof, and d ln S/d x_b = −1.05. Silanol
   hydrogen bonding moves from water (1.17 H-bonds per silanol in water) to ethanol
   (0.80 in ethanol). Shell ethanol points its OH at the surface and its alkyl tail
   outward (⟨cos θ⟩(O→CH₃) = +0.1 to +0.4).
5. **Validation.** Far from the particle the bulk densities are within 1–2 % of
   experiment across the series: water 0.998 and ethanol 0.778 g/cm³. Every window
   averages 300.0 ± 0.1 K. BAR and TI agree within 0–1.8 kcal/mol.

**Uncertainty.** With 64 ps of sampling per window, the first and second halves of
each window differ by 0.2 kcal/mol (water) up to 3–11 kcal/mol (mixtures). The
mixtures relax slowly at the surface. Take about ±5 kcal/mol as the realistic
uncertainty for mixtures; differences between neighbouring compositions are not
resolved, but the trend from water to ethanol is. The x = 0.5 shell composition (and
its Kirkwood–Buff value) is an outlier and probably not converged in 240 ps. The
Kirkwood–Buff integrals and the dielectric estimate are indicative only. Longer
windows (raise `Nw`) would tighten all of these.
