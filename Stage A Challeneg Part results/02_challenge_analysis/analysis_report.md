# Stage A challenge analysis — oxygen-site RDF, coordination and enrichment

**Status:** exploratory, non-equilibrium, finite-size analysis of the existing Stage-A
LAMMPS ReaxFF + QEq trajectories. No Stage-B GROMACS data were used. No simulation was run.
No original simulation file was modified.

**Key gate:** the preceding molecule-integrity check returned **NO-GO** for molecular
RDF/preferential solvation. Ethanol C–C connectivity is only 28.6–57.8% intact and water
O–H connectivity is 60–95% intact. Therefore the analysis below is an **oxygen-site**
analysis: each solvent O is labelled by its **initial parent** (water or ethanol), and
all shell fractions are oxygen-site fractions, **not molecular mole fractions**.

---

## 1. Data and definitions

Recommended production files (one per composition) from the feasibility report:

```
simulations/silica/runs/conditions/<condition>/
```

- `cond00`: `cond00_dense.data`, `stageA_longer.lammpstrj`
- `cond01`: `cond01_dense.data`, `cond01_longer.lammpstrj`
- `cond02`–`cond09`: `condXX_...data`, `condXX_...lammpstrj`
- `cond10`: `cond10_pureEtOH.data`, `cond10_retry.lammpstrj`

**Surface Si definition.** There is no precomputed surface list and the solvent is too
sparse for a solvent-accessibility criterion. Surface Si was defined structurally as
**Si with at least one Si–OH oxygen within 2.0 Å at t = 0**:

- 38 of 58 Si are surface Si in every composition.
- The remaining 20 Si are interior/fully condensed.
- The criterion is purely geometric and is not a chemical surface-area definition.

**Solvent O parent.** Each solvent O (ID > 264, type 2) was classified at t = 0:

- **ethanol-parent O**: exactly one C neighbour within 1.65 Å;
- **water-parent O**: no C neighbour within 1.65 Å.

All 11 initial compositions gave the expected counts (1194/0, 90/10, 80/20, 70/30,
60/40, 50/50, 40/60, 30/70, 20/80, 10/90, 0/100), with zero ambiguous O. This is an
**initial label**, not a surviving molecular identity.

**RDF.** \(g(r)\) was computed per frame with minimum-image distances and normalized by
the number of surface Si, the number of solvent O of the given parent, and the frame
volume. Curves are averaged over frames; the frame standard deviation is saved in the
CSV. The RDFs are noisy because there are only 10 frames (20 for cond10), 100 solvent
molecules in the mixtures, and 0.5 ps of production.

**First-shell cutoff.** Apparent first peaks/minima were extracted from smoothed RDFs,
but several minima are shallow or poorly defined. For composition comparisons a
**common cutoff \(r_c = 3.5\) Å** was used; sensitivity was tested at
3.0, 3.25, 3.5, 3.75, 4.0, 4.5 and 5.0 Å. The apparent RDF minimum is reported
separately and is not used as the primary cutoff.

**Coordination and shell fraction.** For each frame, the minimum distance of each solvent
O to any surface Si was computed. An O was counted **once** if that minimum was below
\(r_c\). Then

\[
\mathrm{CN}_W=\frac{N_W^{\rm shell}}{N_{\rm surface\,Si}},\qquad
\mathrm{CN}_E=\frac{N_E^{\rm shell}}{N_{\rm surface\,Si}},
\]

\[
x_{O,E}^{\rm shell}=\frac{N_E^{\rm shell}}{N_E^{\rm shell}+N_W^{\rm shell}},
\qquad
\Delta x_O=x_{O,E}^{\rm shell}-x_{O,E}^{\rm bulk}.
\]

\(\Delta x_O<0\) means water-parent O enrichment (ethanol-parent O depletion) in the
first shell. This is an **oxygen-site** quantity.

**Statistics.** Frame mean and frame standard deviation; block error from 2 blocks of
5 frames (4 blocks of 5 for the 20-frame cond10 run). No convergence is claimed.

---

## 2. RDF results

Apparent first peaks and minima are in `rdf_peaks_minima.csv`; each composition/species
has its own CSV in `rdf_data/`.

Representative values:

| Composition | Species | Apparent peak \(r\) (Å) | Peak \(g\) | Apparent minimum \(r\) (Å) | Minimum \(g\) |
|---|---|---:|---:|---:|---:|
| cond00 (x=0.0) | water-parent O | 3.325 | 1.03 | 3.425 | 1.02 |
| cond01 (x=0.1) | water-parent O | 3.525 | 7.17 | 3.825 | 5.29 |
| cond01 (x=0.1) | ethanol-parent O | 3.525 | 3.72 | 3.825 | 0.61 |
| cond02 (x=0.2) | water-parent O | 3.425 | 6.97 | 3.525 | 6.37 |
| cond02 (x=0.2) | ethanol-parent O | 4.425 | 2.78 | 4.775 | 1.22 |
| cond05 (x=0.5) | water-parent O | 3.575 | 4.32 | 3.875 | 1.86 |
| cond05 (x=0.5) | ethanol-parent O | 2.825 | 2.39 | 3.375 | 1.68 |
| cond08 (x=0.8) | water-parent O | 3.775 | 2.73 | 4.075 | 1.12 |
| cond08 (x=0.8) | ethanol-parent O | 2.825 | 1.34 | 3.325 | 1.03 |
| cond10 (x=1.0) | ethanol-parent O | 2.575 | 3.32 | 3.725 | 0.82 |

**Important:** peak heights are not directly comparable across compositions because the
bulk solvent O density changes strongly (pure water is dense; mixtures are dilute). The
RDF is useful for checking that the first contact is in the 3–4 Å range, not for ranking
preferential adsorption by peak height.

Plots:

- `rdf_Si_Owater_selected_1200.{pdf,png}`
- `rdf_Si_Oethanol_selected_1200.{pdf,png}`

The plotted curves are lightly smoothed for display; the CSV contains the raw
frame-averaged \(g(r)\) and frame standard deviation.

---

## 3. Coordination numbers

At \(r_c=3.5\) Å, per surface Si:

| Composition | \(x_{\rm EtOH}\) | CN water-parent O | CN ethanol-parent O | CN total |
|---|---:|---:|---:|---:|
| cond00 | 0.0 | 2.371 | 0.000 | 2.371 |
| cond01 | 0.1 | 0.816 | 0.039 | 0.855 |
| cond02 | 0.2 | 0.945 | 0.082 | 1.026 |
| cond03 | 0.3 | 0.653 | 0.184 | 0.837 |
| cond04 | 0.4 | 0.276 | 0.132 | 0.408 |
| cond05 | 0.5 | 0.326 | 0.295 | 0.621 |
| cond06 | 0.6 | 0.205 | 0.271 | 0.476 |
| cond07 | 0.7 | 0.242 | 0.261 | 0.503 |
| cond08 | 0.8 | 0.126 | 0.337 | 0.463 |
| cond09 | 0.9 | 0.097 | 0.313 | 0.411 |
| cond10 | 1.0 | 0.000 | 0.688 | 0.688 |

Frame standard deviations and block errors are in `coordination_numbers.csv`.
The low mixture CNs (0.4–1.0 total) reflect the dilute, finite system; they are not
bulk-liquid coordination numbers. Pure water is a different, dense system
(CN water = 2.37).

Plot: `cn_vs_bulk_1200.{pdf,png}`.

---

## 4. Oxygen-site shell composition and enrichment

At \(r_c=3.5\) Å:

| Composition | \(x_{\rm EtOH}^{\rm bulk}\) | \(x_{O,E}^{\rm shell}\) (mean ± block error) | \(\Delta x_O\) (mean ± block error) |
|---|---:|---:|---:|
| cond00 | 0.0 | 0.000 ± 0.000 | +0.000 ± 0.000 |
| cond01 | 0.1 | 0.045 ± 0.008 | −0.055 ± 0.008 |
| cond02 | 0.2 | 0.080 ± 0.001 | −0.120 ± 0.001 |
| cond03 | 0.3 | 0.219 ± 0.005 | −0.081 ± 0.005 |
| cond04 | 0.4 | 0.331 ± 0.052 | −0.069 ± 0.052 |
| cond05 | 0.5 | 0.478 ± 0.022 | −0.022 ± 0.022 |
| cond06 | 0.6 | 0.573 ± 0.018 | −0.027 ± 0.018 |
| cond07 | 0.7 | 0.508 ± 0.058 | −0.192 ± 0.058 |
| cond08 | 0.8 | 0.724 ± 0.020 | −0.076 ± 0.020 |
| cond09 | 0.9 | 0.763 ± 0.019 | −0.137 ± 0.019 |
| cond10 | 1.0 | 1.000 ± 0.000 | +0.000 ± 0.000 |

**Interpretation:** every mixture has \(\Delta x_O<0\), i.e. the first-shell oxygen
population is enriched in water-parent O and depleted in ethanol-parent O relative to
the overall solvent O composition. The magnitude is not smooth: it ranges from
−0.022 (x=0.5) to −0.192 (x=0.7), with a mean of −0.087 over the nine mixtures,
and several points have large block errors
(±0.05–0.06). The non-monotonicity is consistent with the short trajectory,
low density, finite box and the fact that the system is not equilibrated. This is an
**exploratory oxygen-site signal**, not a molecular preferential-solvation isotherm.

Plot: `delta_x_O_vs_bulk_1200.{pdf,png}`, `xshell_O_vs_bulk_1200.{pdf,png}`,
`delta_x_O_cutoff_sensitivity_1200.{pdf,png}`.

Cutoff sensitivity (at 3.0, 3.5, 4.0, 4.5, 5.0 Å) is in `cutoff_sensitivity.csv`.
At 3.0 Å several compositions switch sign; at 3.5–5.0 Å \(\Delta x_O\) is negative for
most mixtures, but the magnitude and point-to-point ordering change strongly with cutoff.
No single cutoff is privileged, and the sign change at small cutoff is another indication
that the result is not robust.

---

## 5. Hydrogen bonding (geometric contacts)

Criteria: donor–acceptor distance \(D\!-\!A\le3.5\) Å, hydrogen–acceptor distance
\(H\!-\!A\le2.5\) Å, and \(D\!-\!H\!-\!A\) angle \(\ge120^\circ\).

Counts were split by **initial parent labels**:

- silica OH → water-parent O;
- silica OH → ethanol-parent O;
- water H → silica O;
- ethanol H → silica O;
- water H → ethanol-parent O;
- ethanol H → water-parent O.

Ranges of the per-donor averages over the 11 compositions:

| Contact type | Per-donor range |
|---|---:|
| silica OH → water O | 0.000–0.688 |
| silica OH → ethanol O | 0.000–0.060 |
| water H → silica O | 0.096–0.594 |
| ethanol H → silica O | 0.084–0.310 |
| water H → ethanol O | 0.000–0.350 |
| ethanol H → water O | 0.000–0.540 |

The largest silica–water H-bond contact is in pure water; silica–ethanol contacts are
small but increase in ethanol-rich mixtures. Because the molecules are not intact,
these are **geometric contacts under initial-parent labels**, not confirmed molecular
H-bonds. Per-frame counts and per-donor values are in `hbonds_framewise.csv` and
`hbond_summary.csv`.

Plot: `hbonds_vs_bulk_1200.{pdf,png}`.

---

## 6. Statistical and cutoff analysis

- Frame averages and frame standard deviations are in every summary CSV.
- Block errors use 2 blocks of 5 frames for 10-frame runs and 4 blocks of 5 for the
  20-frame cond10 run. These are screening uncertainties, not converged errors.
- Cutoff sensitivity: 3.0–5.0 Å in `cutoff_sensitivity.csv`.
- RDF frame-to-frame standard deviation: in each `rdf_data/*.csv`.
- Trajectory length: 0.5 ps (10 frames) for cond00–cond09; 0.5 ps (20 frames) for
  cond10.
- Temperatures: 426–678 K for mixtures; pure water 308 K; pure ethanol 520 K.
- Densities: 0.32–0.36 g/cm³ for mixtures; pure water 1.46 g/cm³; pure ethanol
  0.40 g/cm³.

No convergence is claimed.

---

## 7. Scientific interpretation

1. **The molecular analysis is not defensible.** The integrity gate showed ethanol
   C–C connectivity only 28.6–57.8% intact and water O–H connectivity 60–95% intact.
   The Stage-A trajectories are chemically altered, hot, dilute and short. Molecular
   \(x_{\rm EtOH}^{\rm shell}\) and molecular \(\Delta x\) are therefore not reported.

2. **The oxygen-site fallback is feasible and was completed.** Using initial O parent
   labels, the first shell around 38 hydroxylated surface Si is enriched in water-parent
   O relative to the overall solvent O composition in every mixture. \(\Delta x_O\) is
   negative, between −0.022 and −0.192.

3. **The trend is not smooth and not converged.** The point-to-point variation is larger
   than a simple monotonic trend; block errors reach ±0.05–0.06. The mixtures have only
   100 solvent molecules, are 0.32–0.36 g/cm³, and are at 426–678 K. This is not a
   bulk-liquid preferential-solvation isotherm.

4. **H-bond contacts are exploratory.** Silica–water contacts dominate at low/intermediate
   ethanol; silica–ethanol contacts increase at high ethanol, but the per-donor counts are
   small and noisy. They are consistent with the oxygen-site water enrichment but do not
   prove a molecular mechanism.

5. **No free-energy claim.** Nothing here proves or explains the solvation free-energy
   trend. Stage B is not used. The Stage-A result is a structural, exploratory observation
   only.

---

## 8. Most useful results for a five-slide presentation

1. **Integrity gate:** Stage-A solvent molecules are not chemically intact enough for
   molecular preferential solvation: ethanol C–C 28.6–57.8%, water O–H 60–95%.
2. **Fallback:** a complete oxygen-site analysis was performed rather than fabricating
   molecular mole fractions.
3. **Surface definition:** 38 of 58 Si are hydroxylated surface Si; 3.5 Å first-shell
   cutoff; each solvent O counted once.
4. **Main exploratory signal:** water-parent O is enriched in the first shell in every
   mixture, \(\Delta x_O=-0.02\) to \(-0.19\); the trend is non-monotonic and not
   converged.
5. **Limitations:** 0.5 ps, 10 frames, 426–678 K, 0.32–0.36 g/cm³, 100 solvent molecules,
   no bond orders; this is preliminary and does not prove the free-energy trend.

---

## 9. Files

| File | Contents |
|---|---|
| `rdf_data/rdf_Si_Owater_<cond>.csv` | raw frame-averaged water-parent O RDF |
| `rdf_data/rdf_Si_Oethanol_<cond>.csv` | raw frame-averaged ethanol-parent O RDF |
| `rdf_data/rdf_Si_Ototal_<cond>.csv` | total solvent O RDF |
| `rdf_peaks_minima.csv` | apparent peaks/minima |
| `coordination_numbers.csv` | CN water/ethanol/total, frame std, block error |
| `cutoff_sensitivity.csv` | CN and \(\Delta x_O\) at 3.0–5.0 Å |
| `preferential_solvation_summary.csv` | oxygen-site shell fraction and \(\Delta x_O\) |
| `hbonds_framewise.csv` | per-frame geometric H-bond contacts |
| `hbond_summary.csv` | per-composition H-bond summary |
| `surface_si.csv` | surface Si IDs and criterion |
| `molecular_integrity_report.txt` | copied integrity report |
| `molecular_integrity_summary.csv` | copied integrity summary |
| `stageA_challenge_analysis.py` | reproducible analysis script |
| `rdf_Si_Owater_selected_1200.*` | water-parent RDF plot |
| `rdf_Si_Oethanol_selected_1200.*` | ethanol-parent RDF plot |
| `cn_vs_bulk_1200.*` | CN plot |
| `delta_x_O_vs_bulk_1200.*` | oxygen-site enrichment plot |
| `xshell_O_vs_bulk_1200.*` | shell composition plot |
| `delta_x_O_cutoff_sensitivity_1200.*` | cutoff sensitivity plot |
| `hbonds_vs_bulk_1200.*` | H-bond contact plot |
| `analysis_report.pdf` | consolidated PDF report |
