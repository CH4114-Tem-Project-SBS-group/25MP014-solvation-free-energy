# Stage A Challenge Part — Feasibility Report

**Project:** Solvation of a Silica Nanoparticle in Water–Ethanol Mixtures: A Molecular Dynamics Study

**Scope of this report:** read-only inspection of the existing Stage-A LAMMPS/ReaxFF+QEq files.
No RDF, coordination-number, hydrogen-bond or trajectory calculation was run.
No simulation was started. No original file was modified.

**Folder name:** `Stage A Challeneg Part results` (exact requested spelling).

---

## 0. Bottom line

- All **11 Stage-A compositions** exist as completed LAMMPS runs and have a production trajectory.
- The production trajectories contain **only** `id type element x y z`. There are **no molecule IDs, no bonds, no bond orders, no charges, and no species output**.
- The atom types are only **Si / O / H / C**. Water O and ethanol O are both type **2**; water H and ethanol H are both type **3**. There is no `OW`/`OA` typing.
- The first **264 atoms are exactly the silica nanoparticle** in every data file: **58 Si, 146 O, 60 H**. Solvent atoms have IDs **> 264**. This is a major positive finding: silica atoms can be excluded from solvent selections by atom ID.
- Every mixture contains exactly **100 solvent molecules** in an initial 34 Å box (production NPT box 29.5–33.6 Å): 10–100 ethanol and 90–0 water. Pure water (`cond00`) is different: 1194 water molecules and a dense system.
- The mixture densities are only **0.32–0.36 g/cm³**, temperatures are **426–678 K**, and production is only **0.5 ps / 10 frames**. These are not bulk-liquid equilibrium conditions.
- **Chemical integrity is not proven.** No species/bond-order output exists. Existing order parameters show low four-coordinate Si fractions and short Si–H/O–H contacts in the mixtures. The pure-ethanol `autoconv` run ended in `NaN`; only the retry is usable.
- **Feasibility:** separate RDFs, coordination numbers, Δx and H-bonding are **conditional** on reconstructing solvent labels and proving they survive. If labels break, the honest fallback is **oxygen-site fractions**, not molecular mole fractions.

---

## 1. Complete Stage-A file inventory

### 1.1 Recommended production set (one row per composition)

Base directory:

```
simulations/silica/runs/conditions/<condition>/
```

| Condition | x_EtOH | Production data | Production trajectory | Frames | Atoms | Solvent molecules | EtOH | H2O | T mean (K) | Density (g/cm³) | Si4 fraction |
|---|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| cond00_purewater | 0.0 | `cond00_dense.data` | `stageA_longer.lammpstrj` | 10 | 3846 | 1194 | 0 | 1194 | 307.96 | 1.4631 | 1.0000 |
| cond01_EtOH1H2O9 | 0.1 | `cond01_dense.data` | `cond01_longer.lammpstrj` | 10 | 624 | 100 | 10 | 90 | 425.73 | 0.3275 | 0.8276 |
| cond02_EtOH2H2O8 | 0.2 | `cond02_EtOH2H2O8.data` | `cond02_EtOH2H2O8.lammpstrj` | 10 | 684 | 100 | 20 | 80 | 521.95 | 0.3563 | 0.6897 |
| cond03_EtOH3H2O7 | 0.3 | `cond03_EtOH3H2O7.data` | `cond03_EtOH3H2O7.lammpstrj` | 10 | 744 | 100 | 30 | 70 | 591.01 | 0.3336 | 0.3966 |
| cond04_EtOH4H2O6 | 0.4 | `cond04_EtOH4H2O6.data` | `cond04_EtOH4H2O6.lammpstrj` | 10 | 804 | 100 | 40 | 60 | 546.16 | 0.3249 | 0.5000 |
| cond05_EtOH5H2O5 | 0.5 | `cond05_EtOH5H2O5.data` | `cond05_EtOH5H2O5.lammpstrj` | 10 | 864 | 100 | 50 | 50 | 660.15 | 0.3448 | 0.3621 |
| cond06_EtOH6H2O4 | 0.6 | `cond06_EtOH6H2O4.data` | `cond06_EtOH6H2O4.lammpstrj` | 10 | 924 | 100 | 60 | 40 | 615.21 | 0.3551 | 0.3276 |
| cond07_EtOH7H2O3 | 0.7 | `cond07_EtOH7H2O3.data` | `cond07_EtOH7H2O3.lammpstrj` | 10 | 984 | 100 | 70 | 30 | 677.94 | 0.3407 | 0.2931 |
| cond08_EtOH8H2O2 | 0.8 | `cond08_EtOH8H2O2.data` | `cond08_EtOH8H2O2.lammpstrj` | 10 | 1044 | 100 | 80 | 20 | 643.21 | 0.3363 | 0.2069 |
| cond09_EtOH9H2O1 | 0.9 | `cond09_EtOH9H2O1.data` | `cond09_EtOH9H2O1.lammpstrj` | 10 | 1104 | 100 | 90 | 10 | 605.06 | 0.3450 | 0.2241 |
| cond10_pureEtOH | 1.0 | `cond10_pureEtOH.data` | `cond10_retry.lammpstrj` | 20 | 1164 | 100 | 100 | 0 | 519.67 | 0.4033 | 0.2241 |

Production inputs/logs:

- `cond00`: `in.stageA_longer`, `stageA_longer.log`
- `cond01`: `in.cond01_converge`, `cond01_longer.log`
- `cond02`–`cond09`: `in.autoconv`, `autoconv.log`
- `cond10`: `in.retry`, `cond10_retry.log`

The exact repo-relative paths are in `recommended_stageA_files.csv`.

### 1.2 All trajectory files found (16)

| Condition | Trajectory file | Frames | Atoms | Status / use |
|---|---|---:|---:|---|
| cond00 | `cond00_purewater.lammpstrj` | 3 | 564 | smoke test; not production |
| cond00 | `stageA_converge.lammpstrj` | 10 | 3846 | shorter alternative; not recommended |
| cond00 | `stageA_long.lammpstrj` | 2 | 3846 | short alternative; not recommended |
| cond00 | `stageA_longer.lammpstrj` | 10 | 3846 | **production — use this** |
| cond01 | `cond01_EtOH1H2O9.lammpstrj` | 2 | 624 | smoke test; not production |
| cond01 | `cond01_longer.lammpstrj` | 10 | 624 | **production — use this** |
| cond02 | `cond02_EtOH2H2O8.lammpstrj` | 10 | 684 | **production — use this** |
| cond03 | `cond03_EtOH3H2O7.lammpstrj` | 10 | 744 | **production — use this** |
| cond04 | `cond04_EtOH4H2O6.lammpstrj` | 10 | 804 | **production — use this** |
| cond05 | `cond05_EtOH5H2O5.lammpstrj` | 10 | 864 | **production — use this** |
| cond06 | `cond06_EtOH6H2O4.lammpstrj` | 10 | 924 | **production — use this** |
| cond07 | `cond07_EtOH7H2O3.lammpstrj` | 10 | 984 | **production — use this** |
| cond08 | `cond08_EtOH8H2O2.lammpstrj` | 10 | 1044 | **production — use this** |
| cond09 | `cond09_EtOH9H2O1.lammpstrj` | 10 | 1104 | **production — use this** |
| cond10 | `cond10_pureEtOH.lammpstrj` | 10 | 1164 | **invalid** — `autoconv.log` ends in `NaN`; do not use |
| cond10 | `cond10_retry.lammpstrj` | 20 | 1164 | **production — use this** |

### 1.3 All data/topology files

Every production data file uses:

```
Atoms # charge
id  type  q  x  y  z
```

- `q = 0.0` in the production data files (initial charges; QEq charges are **not** stored in the trajectory).
- **No** `Bonds`, `Angles`, `Dihedrals`, or `Velocities` sections in the production data files.
- The `.final.data` files are from the **10-step smoke tests**, not from production. They contain nonzero QEq charges and velocities, but they are not production restart files.

| Condition | Production data | Atoms | Si | O | H | C | Bonds | Velocities | First 264 atoms |
|---|---|---:|---:|---:|---:|---:|---|---|---|
| cond00 | `cond00_dense.data` | 3846 | 58 | 1340 | 2448 | 0 | no | no | 146 O, 58 Si, 60 H |
| cond01 | `cond01_dense.data` | 624 | 58 | 246 | 300 | 20 | no | no | 146 O, 58 Si, 60 H |
| cond02 | `cond02_EtOH2H2O8.data` | 684 | 58 | 246 | 340 | 40 | no | no | 146 O, 58 Si, 60 H |
| cond03 | `cond03_EtOH3H2O7.data` | 744 | 58 | 246 | 380 | 60 | no | no | 146 O, 58 Si, 60 H |
| cond04 | `cond04_EtOH4H2O6.data` | 804 | 58 | 246 | 420 | 80 | no | no | 146 O, 58 Si, 60 H |
| cond05 | `cond05_EtOH5H2O5.data` | 864 | 58 | 246 | 460 | 100 | no | no | 146 O, 58 Si, 60 H |
| cond06 | `cond06_EtOH6H2O4.data` | 924 | 58 | 246 | 500 | 120 | no | no | 146 O, 58 Si, 60 H |
| cond07 | `cond07_EtOH7H2O3.data` | 984 | 58 | 246 | 540 | 140 | no | no | 146 O, 58 Si, 60 H |
| cond08 | `cond08_EtOH8H2O2.data` | 1044 | 58 | 246 | 580 | 160 | no | no | 146 O, 58 Si, 60 H |
| cond09 | `cond09_EtOH9H2O1.data` | 1104 | 58 | 246 | 620 | 180 | no | no | 146 O, 58 Si, 60 H |
| cond10 | `cond10_pureEtOH.data` | 1164 | 58 | 246 | 660 | 200 | no | no | 146 O, 58 Si, 60 H |

**All 11 data files have the same first 264 atoms: the silica nanoparticle.**
This was verified by atom ID and type count. It means:

- silica Si = type 1, IDs 1–264;
- silica O = type 2, IDs 1–264;
- silica H = type 3, IDs 1–264;
- solvent atoms = IDs > 264.

### 1.4 Atom-type mapping

| LAMMPS type | Element | Mass (amu) | Present in |
|---:|---|---:|---|
| 1 | Si | 28.0855 | silica nanoparticle |
| 2 | O | 15.9994 | silica O, water O, ethanol O |
| 3 | H | 1.008 | silica OH H, water H, ethanol H |
| 4 | C | 12.011 | ethanol only |

The `pair_coeff` line in every production input is:

```
pair_coeff * * ffield.reax Si O H C
```

### 1.5 What is absent from the saved Stage-A output

- No molecule IDs.
- No bonds, angles, dihedrals, or bond orders.
- No `fix reaxff/species` output.
- No `fix reaxff/bonds` output.
- No dynamic QEq charges in the dump.
- No `OW`/`OA` atom types.
- No velocities in the production data files.
- No production restart file with bonds.

The dump header is exactly:

```
ITEM: ATOMS id type element x y z
```

---

## 2. Stage-A system composition and scientific caveats

### 2.1 Exact solvent counts

The initial stoichiometry is exact and internally consistent:

| x_EtOH | Ethanol | Water | Total solvent |
|---:|---:|---:|---:|
| 0.0 | 0 | 1194 | 1194 |
| 0.1 | 10 | 90 | 100 |
| 0.2 | 20 | 80 | 100 |
| 0.3 | 30 | 70 | 100 |
| 0.4 | 40 | 60 | 100 |
| 0.5 | 50 | 50 | 100 |
| 0.6 | 60 | 40 | 100 |
| 0.7 | 70 | 30 | 100 |
| 0.8 | 80 | 20 | 100 |
| 0.9 | 90 | 10 | 100 |
| 1.0 | 100 | 0 | 100 |

Ethanol count = `N_C/2`; water count = `N_O - 146 - N_ethanol`.
This is valid for the **initial** data. It is not yet proven for the production frames.

### 2.2 Temperature, density, and trajectory length

From the existing `results/stageA_summary.csv`:

| Condition | T mean (K) | T block std (K) | Density (g/cm³) | Density block std | Si4 fraction | Convergence screen |
|---|---:|---:|---:|---:|---:|---|
| cond00 | 307.96 | 5.61 | 1.4631 | 0.168 | 1.0000 | True |
| cond01 | 425.73 | 58.46 | 0.3275 | 0.0383 | 0.8276 | False |
| cond02 | 521.95 | 19.08 | 0.3563 | 0.0485 | 0.6897 | False |
| cond03 | 591.01 | 40.68 | 0.3336 | 0.0341 | 0.3966 | False |
| cond04 | 546.16 | 19.35 | 0.3249 | 0.0288 | 0.5000 | False |
| cond05 | 660.15 | 76.71 | 0.3448 | 0.0285 | 0.3621 | False |
| cond06 | 615.21 | 46.53 | 0.3551 | 0.0247 | 0.3276 | False |
| cond07 | 677.94 | 31.65 | 0.3407 | 0.0183 | 0.2931 | False |
| cond08 | 643.21 | 28.42 | 0.3363 | 0.0143 | 0.2069 | False |
| cond09 | 605.06 | 36.48 | 0.3450 | 0.0158 | 0.2241 | False |
| cond10 | 519.67 | 79.33 | 0.4033 | 0.0332 | 0.2241 | False |

The mixtures are **not at 300 K** and **not at liquid density**. The initial box is 34 Å (production NPT box 29.5–33.6 Å) with only 100 solvent molecules, i.e. a dilute, finite system rather than a bulk reservoir. Pure water (`cond00`) is a different, dense system (1194 water molecules, ~1.46 g/cm³). Therefore:

- “bulk” composition can only mean the **overall solvent stoichiometry**, not a true bulk phase.
- the first solvation shell may contain a large fraction of all solvent molecules.
- the pure-water point is not directly comparable to the mixtures in density or system size.

### 2.3 Chemical integrity

No species/bond-order file exists, so intactness **cannot be certified** from the saved output. Existing analysis raises warning flags:

- `Si4` fraction: 1.00 in pure water, but **0.21–0.83** in mixtures.
- Mean nearest Si–O distance: 1.54–1.85 Å.
- Mean nearest O–H distance: 1.36–1.61 Å (normal O–H is ~0.97 Å; the larger values may reflect H-bonding or bond breaking).
- Minimum Si–H distance: 1.55–2.09 Å in some runs.
- `cond10` `autoconv` log ends in `NaN`; only `cond10_retry` is valid.

These may be analysis artifacts (nearest-neighbor distances do not prove bonds), but they are sufficient reason **not to assume** that water, ethanol, or the silica framework remain intact. The next step must explicitly test this.

---

## 3. Feasibility of the requested analyses A–F

| Analysis | Feasibility | Reason | Requirement |
|---|---|---|---|
| **A. Separate RDFs** Si(surface)–O(water), Si(surface)–O(ethanol) | **Conditional** | No OW/OA types, no molecule IDs, no bonds. Solvent O labels must be reconstructed from C–O connectivity; surface Si subset must be defined geometrically. | Build static labels at t=0 and check survival in every frame. If labels fail, report O-site RDFs instead. |
| **B. First RDF peaks/minima and shell cutoffs** | **Conditional / weak** | Only 10 frames over 0.5 ps (20 for cond10), high T and low density. RDFs will be noisy; the first minimum may be poorly defined. | Use all frames, wide bins, cutoff sensitivity 0.40–0.60 nm. Do not over-interpret one minimum. |
| **C. Water/ethanol O coordination around silica** | **Conditional** | Possible after labels are reconstructed. Count each molecule once. Short trajectories and low density give large statistical uncertainty. | Molecule IDs from reconstructed labels; block averages; report frame-to-frame scatter. |
| **D. Preferential solvation: x_bulk, x_shell, Δx** | **Conditional** | Bulk composition is known exactly (100 molecules). Shell composition requires intact labels; the finite initial 34 Å box (production 29.5–33.6 Å) with 100 molecules is not a bulk reservoir. | If labels fail, report oxygen-site fractions, not molecular mole fractions. State finite-size/density limitation. |
| **E. H-bonding** silica–water, silica–ethanol, water–ethanol | **Conditional** | Donors/acceptors can be assigned after labels, but there are no bond orders and only 0.5 ps. H-bond lifetimes are not meaningful. | Static/occupancy H-bond counts only; report definition and per-frame average. |
| **F. Block averages, uncertainties, cutoff sensitivity** | **Limited** | 10 frames (0.5 ps); 20 frames for cond10. Only 2–4 blocks possible; no independent replicates; systems are not equilibrated. | Report block and frame scatter; label exploratory, not converged. |

**Feasibility summary:** the analyses are **not impossible**, but they are **conditional on molecule reconstruction and integrity**. A direct “molecular Δx” claim from the raw atom types is **not** defensible.

---

## 4. Missing information and technical obstacles

1. **No molecule IDs or bonds.**  
   `atom_style charge` and `Atoms # charge` give only `id type q x y z`.

2. **No water/ethanol oxygen distinction.**  
   Both are type 2. Without connectivity, `x_EtOH^shell` cannot be computed from types alone.

3. **No ReaxFF bond orders or species.**  
   No `fix reaxff/species`, no `fix reaxff/bonds`, no bond-order dump.

4. **No charges in the trajectory.**  
   QEq charges are computed but not saved in the production dumps. The `.final.data` charges are from 10-step smoke tests, not production.

5. **Low density / finite box.**  
   Mixtures contain only 100 solvent molecules in an initial 34 Å box (production NPT box 29.5–33.6 Å); densities are 0.32–0.36 g/cm³. This is not a bulk liquid.

6. **High temperature.**  
   Mixture production temperatures are 426–678 K, not 300 K. The runs fail the existing convergence screen.

7. **Very short production.**  
   0.5 ps and 10 frames for most compositions; 0.5 ps and 20 frames for cond10. Block averages will be weak.

8. **Possible chemical reactions / framework changes.**  
   Low `Si4` fraction, elongated O–H distances, and short Si–H contacts. Intactness is unproven.

9. **No precomputed surface-Si list.**  
   All 58 Si are known, but the surface subset requires a geometric definition that does not yet exist.

10. **Existing RDFs are not usable for this question.**  
    `results/condXX_rdf.csv` contains total `g_SiO`, `g_OO`, `g_OH`, `g_SiH`; the O selection includes silica O. The `g_SiO` peak at ~1.64 Å is the silica Si–O bond, not the solvation shell.

11. **Existing JSON metadata is mislabeled.**  
    Every `results/condXX_analysis.json` has `"condition": "cond00_purewater"` even when `natoms` and structure values differ. Use the filename and numeric fields, not the `condition` string.

12. **Pure ethanol `autoconv` failed.**  
    `cond10_pureEtOH.lammpstrj` comes from a run whose log ends in `NaN`; use only `cond10_retry.lammpstrj`.

13. **No independent replicates.**  
    No duplicate seeds or independent boxes for uncertainty estimation.

---

## 5. Recommended analysis workflow

### Step 0 — Freeze the file set

Use only the production files in Section 1.1. Do not use smoke-test trajectories or `.final.data` files.

### Step 1 — Build static solvent labels at t = 0

Use the initial production data file:

- Silica: atom IDs 1–264.
- Solvent O: type 2, ID > 264.
- Ethanol O: solvent O with a C neighbor within ~1.7 Å.
- Water O: solvent O with no C neighbor.
- Ethanol C: type 4; each ethanol should have two C atoms with a C–C bond.
- Water H: type 3 attached to a water O within ~1.2 Å.
- Ethanol H: type 3 attached to ethanol O/C.
- Silica OH H: type 3, ID ≤ 264.

A static inspection of `cond05` at t = 0 (initial data only) found exactly:

- 50 solvent O with 1 C neighbor → ethanol O;
- 50 solvent O with 0 C neighbors → water O;
- 50 O with 1 H and 50 O with 2 H;
- 100 C atoms, each with one C neighbor.

This confirms that initial labels are separable. It does **not** prove they survive production.

### Step 2 — Define the surface Si set

Do not use all 58 Si blindly. Define surface Si geometrically, for example:

- Si with at least one solvent O within 3.5 Å in the first frame, or
- Si whose solvent-accessible exposure is above a documented threshold.

Record the criterion and the number of surface Si. The exact list does not exist yet and must not be invented.

### Step 3 — Per-frame integrity check

For every frame and every labeled molecule:

- ethanol O: check it still has a C neighbor within ~1.7 Å;
- water O: check it still has no C neighbor and two H neighbors within ~1.2 Å;
- flag any O that changes class, any C–O bond breaking, any proton transfer;
- check the silica framework separately (Si–O coordination).

**Go/no-go:**

| Intact fraction | Action |
|---|---|
| ≥ 95% | proceed to RDF/CN/Δx with flagged molecules excluded |
| 80–95% | proceed, but report the loss and test sensitivity |
| < 80% | do **not** claim molecular mole fractions; report O-site fractions only |

### Step 4 — Separate RDFs

Compute, over all frames:

- Si(surface)–O(water)
- Si(surface)–O(ethanol)

Use the same box and minimum-image convention. Report the first peak and first minimum. Do not reuse the existing total `g_SiO`.

### Step 5 — First shell and coordination numbers

- Choose a common cutoff from the first minimum; test 0.40–0.60 nm.
- Count each solvent **molecule once**, through its O atom.
- Count a molecule as first-shell if its O is within the cutoff of any surface Si.
- Compute CN_water and CN_ethanol per surface Si.
- Report frame-to-frame scatter and 2–4 block averages.

### Step 6 — Preferential solvation

- Bulk: `x_bulk = N_ethanol/(N_ethanol + N_water)` from the reconstructed labels.
- Shell: `x_shell = N_ethanol_shell/(N_ethanol_shell + N_water_shell)`.
- `Δx = x_shell - x_bulk`.
- Report the enrichment factor and the number of molecules in the shell.
- If labels fail, report **oxygen-site fractions** and explicitly say they are not molecular mole fractions.

### Step 7 — Hydrogen bonding

Define donors/acceptors explicitly:

- silica OH → water O;
- silica OH → ethanol O;
- water H → silica O;
- ethanol H → silica O;
- water–ethanol H-bonds.

Report per-frame averages and the geometric criterion. Do not interpret lifetimes from 0.5 ps.

### Step 8 — Statistical reporting

- 10 frames (cond10: 20) → at most 2–4 blocks.
- Report frame-to-frame standard deviation, block standard deviation, and cutoff sensitivity.
- Label everything **exploratory / non-equilibrium**, not converged.
- Do not compare to Stage B or claim a free-energy link.

---

## 6. Exact files for subsequent calculations

Use the repo-relative paths below. The base directory is:

```
simulations/silica/runs/conditions/<condition>/
```

| Condition | Data (topology/coordinates) | Trajectory | Log | Input |
|---|---|---|---|---|
| cond00_purewater | `cond00_dense.data` | `stageA_longer.lammpstrj` | `stageA_longer.log` | `in.stageA_longer` |
| cond01_EtOH1H2O9 | `cond01_dense.data` | `cond01_longer.lammpstrj` | `cond01_longer.log` | `in.cond01_converge` |
| cond02_EtOH2H2O8 | `cond02_EtOH2H2O8.data` | `cond02_EtOH2H2O8.lammpstrj` | `autoconv.log` | `in.autoconv` |
| cond03_EtOH3H2O7 | `cond03_EtOH3H2O7.data` | `cond03_EtOH3H2O7.lammpstrj` | `autoconv.log` | `in.autoconv` |
| cond04_EtOH4H2O6 | `cond04_EtOH4H2O6.data` | `cond04_EtOH4H2O6.lammpstrj` | `autoconv.log` | `in.autoconv` |
| cond05_EtOH5H2O5 | `cond05_EtOH5H2O5.data` | `cond05_EtOH5H2O5.lammpstrj` | `autoconv.log` | `in.autoconv` |
| cond06_EtOH6H2O4 | `cond06_EtOH6H2O4.data` | `cond06_EtOH6H2O4.lammpstrj` | `autoconv.log` | `in.autoconv` |
| cond07_EtOH7H2O3 | `cond07_EtOH7H2O3.data` | `cond07_EtOH7H2O3.lammpstrj` | `autoconv.log` | `in.autoconv` |
| cond08_EtOH8H2O2 | `cond08_EtOH8H2O2.data` | `cond08_EtOH8H2O2.lammpstrj` | `autoconv.log` | `in.autoconv` |
| cond09_EtOH9H2O1 | `cond09_EtOH9H2O1.data` | `cond09_EtOH9H2O1.lammpstrj` | `autoconv.log` | `in.autoconv` |
| cond10_pureEtOH | `cond10_pureEtOH.data` | `cond10_retry.lammpstrj` | `cond10_retry.log` | `in.retry` |

Full paths are in `recommended_stageA_files.csv`.

---

## 7. Next analysis step (recommended)

**Do not start with RDFs.** First implement a read-only **solvent-label and integrity check**:

1. Parse each production data file and build solvent molecule labels at t = 0 from C–O and O–H connectivity.
2. Parse each production trajectory and check, frame by frame, whether each labeled water/ethanol molecule remains intact.
3. Report the intact fraction per composition and flag any reaction/proton transfer.
4. Only if the intact fraction is acceptable, proceed to the separate Si–O(water)/Si–O(ethanol) RDFs and Δx.

This gate is essential: if water and ethanol are not intact, a molecular `x_EtOH^shell` would be a fabricated quantity. In that case the correct output is **oxygen-site fractions**, not molecular mole fractions.

---

## 8. Inventory files in this folder

- `file_inventory.csv` — all 125 files in the 11 condition directories, with role and production flag.
- `data_inventory.csv` — all production topology/coordinate files, atom counts, box, bonds/velocities.
- `trajectory_inventory.csv` — all 16 trajectory files, frames, atoms, time steps, validity.
- `recommended_stageA_files.csv` — exact production data/trajectory/log/input per composition.
- `analysis_feasibility.csv` — feasibility table A–F.
- `build_inventory.py` — read-only script that generated the CSV inventories.
