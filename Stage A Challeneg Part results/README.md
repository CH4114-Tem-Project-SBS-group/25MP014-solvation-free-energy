# Stage A Challenge Part Results

This folder contains the Stage-A-only challenge workflow for
**Solvation of a Silica Nanoparticle in Water–Ethanol Mixtures**.

No Stage-B GROMACS data were used. No new simulations were run. Original Stage-A
files were not modified.

## Contents

| Path | Contents |
|---|---|
| `FEASIBILITY_REPORT.md/.pdf` | read-only inventory of all 11 Stage-A runs, atom types, trajectories, analysis feasibility |
| `file_inventory.csv`, `trajectory_inventory.csv`, `data_inventory.csv` | complete file inventories |
| `recommended_stageA_files.csv` | exact production data/trajectory/log/input per composition |
| `01_molecule_integrity/` | initial solvent reconstruction, first-frame validation, frame-by-frame geometric integrity, threshold sensitivity |
| `02_challenge_analysis/` | oxygen-site RDFs, coordination numbers, oxygen-site enrichment, geometric H-bond contacts, statistics and consolidated report |

## Main outcome

1. **Molecule integrity: NO-GO for molecular analysis.**
   Ethanol C–C connectivity is only 28.6–57.8% intact; water O–H connectivity is
   60–95% intact. The Stage-A trajectories are chemically altered, hot, dilute and short.

2. **Oxygen-site fallback completed.**
   Each solvent O was labelled by its initial parent (water vs ethanol). Separate
   Si(surface)–O(water-parent) and Si(surface)–O(ethanol-parent) RDFs, coordination
   numbers, shell fractions and geometric H-bond contacts were computed.

3. **Exploratory signal.**
   Water-parent O is enriched in the first shell in every mixture:
   \(\Delta x_O=-0.022\) to \(-0.192\). The trend is non-monotonic, cutoff-sensitive
   and not converged. This is **not** a molecular preferential-solvation result and
   does **not** prove the free-energy trend.

## Most useful files for the five-slide presentation

- `01_molecule_integrity/INTEGRITY_SUMMARY.pdf`
- `02_challenge_analysis/analysis_report.pdf`
- `02_challenge_analysis/delta_x_O_vs_bulk_1200.png`
- `02_challenge_analysis/cn_vs_bulk_1200.png`
- `02_challenge_analysis/rdf_Si_Owater_selected_1200.png`
- `02_challenge_analysis/rdf_Si_Oethanol_selected_1200.png`
- `02_challenge_analysis/hbonds_vs_bulk_1200.png`
