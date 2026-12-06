# Stage A — Solvent molecule reconstruction and integrity check

**Status: NO-GO for molecular RDF / preferential-solvation analysis.**

This folder contains the first post-processing task of the Stage-A challenge:

- initial solvent labels reconstructed from the production data geometry;
- first-frame atom-ID/type validation;
- frame-by-frame geometric C–C, C–O and O–H connectivity checks;
- tight/nominal/loose threshold sensitivity;
- intact fractions and ambiguous/reacted counts.

No RDF, coordination number, or free energy was computed. No simulation was run.
No original Stage-A file was modified.

## Main result

All 11 initial compositions reproduced the expected solvent counts exactly
(1194/0, 90/10, 80/20, 70/30, 60/40, 50/50, 40/60, 30/70, 20/80, 10/90, 0/100),
with no initially ambiguous molecule. Atom IDs and types match the first trajectory
frame for all compositions.

However, by the first saved production frame the geometric connectivity is already
heavily changed:

- ethanol C–C intact fraction: mean **28.6–57.8%** (worst frame 28.6%)
- water O–H intact fraction: mean **65.9–95.4%** (worst frame 60.0%)
- pure water (`cond00`): mean **65.9%**, worst frame **62.6%**
- no composition has both water and ethanol ≥80% intact.

The dominant ethanol failure is **C–C bond loss**; the dominant water failure is
**O–H bond loss**. C–O loss and extra H/C contacts are also recorded.

## Recommendation

**NO-GO** for molecular Si–O(water)/Si–O(ethanol) RDFs and molecular
preferential-solvation Δx from these Stage-A trajectories.

If oxygen-site information is still required, a separate **oxygen-site analysis**
that does not claim molecular identity is the only defensible fallback.

## Files

| File | Contents |
|---|---|
| `initial_molecule_mapping.csv` | atom ID → molecule ID/type/role, initial coordinates |
| `framewise_integrity.csv` | per-frame intact/broken/reacted/ambiguous counts and event counts |
| `composition_integrity_summary.csv` | per-composition mean/min/final fractions and screening |
| `connectivity_threshold_sensitivity.csv` | tight/nominal/loose threshold sensitivity |
| `integrity_report.txt` | human-readable report |
| `reconstruct_and_check_integrity.py` | analysis script |
| `INTEGRITY_SUMMARY.pdf` | summary PDF |

Geometric connectivity is **not** ReaxFF bond-order information. The trajectories
contain no bond orders or species output; the intact fractions are screening criteria,
not proof of chemical validity.
