# Stage A challenge analysis — oxygen-site fallback

**Status: exploratory, non-equilibrium, finite-size. Molecular analysis = NO-GO.**
All shell fractions here are **oxygen-site fractions by initial O parent**, not
molecular mole fractions.

## Why oxygen-site?

The molecule-integrity check (`../01_molecule_integrity/`) found:

- ethanol C–C connectivity only **28.6–57.8%** intact;
- water O–H connectivity **60–95%** intact;
- no ReaxFF bond orders or species output saved.

A molecular \(x_{\rm EtOH}^{\rm shell}\) and molecular \(\Delta x\) are therefore not
defensible. The fallback is to label each solvent O by its initial parent and compute
oxygen-site RDFs, coordination and enrichment.

## Main results

- Surface Si: **38 of 58** Si are hydroxylated surface Si (Si with Si–OH within 2.0 Å).
- First-shell cutoff: **3.5 Å** common; sensitivity 3.0–5.0 Å.
- Each solvent O counted once through its minimum distance to any surface Si.
- First-shell water-parent O is enriched in every mixture:
  \(\Delta x_O=-0.022\) to \(-0.192\).
- The trend is non-monotonic and not converged; block errors reach ±0.05–0.06.
- At 3.0 Å several compositions switch sign; the result is not robust to the cutoff.
- H-bond contacts are geometric contacts under initial-parent labels, not confirmed
  molecular bonds.

## Files

| File | Contents |
|---|---|
| `rdf_data/rdf_Si_Owater_<cond>.csv` | water-parent O RDF (r, g, g_std) |
| `rdf_data/rdf_Si_Oethanol_<cond>.csv` | ethanol-parent O RDF |
| `rdf_data/rdf_Si_Ototal_<cond>.csv` | total solvent O RDF |
| `rdf_peaks_minima.csv` | apparent first peaks/minima |
| `coordination_numbers.csv` | CN water/ethanol/total, frame std, block error |
| `cutoff_sensitivity.csv` | CN and Δx_O at 3.0–5.0 Å |
| `preferential_solvation_summary.csv` | oxygen-site shell fraction and Δx_O |
| `hbonds_framewise.csv` | per-frame geometric H-bond contacts |
| `hbond_summary.csv` | per-composition H-bond summary |
| `surface_si.csv` | surface Si IDs and criterion |
| `molecular_integrity_report.txt` | copied molecule-integrity report |
| `molecular_integrity_summary.csv` | copied molecule-integrity summary |
| `stageA_challenge_analysis.py` | reproducible analysis script |
| `analysis_report.md` / `.pdf` | consolidated interpretation |
| `rdf_*_1200.*`, `cn_vs_bulk_1200.*`, `delta_x_O_*_1200.*`, `hbonds_vs_bulk_1200.*` | plots |

## Limitations

Stage-A production is 0.5 ps (10 frames; 20 for cond10), 426–678 K for mixtures,
0.32–0.36 g/cm³, only 100 solvent molecules, no bond orders, and not equilibrated.
No convergence and no free-energy claim are made.
