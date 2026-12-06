# Six-composition silica–solvent decoupling — preliminary report

**Status: PRELIMINARY / NOT CONVERGED.** Short sampling; do not treat as final.

## Protocol
- Classical GROMACS model: frozen ClayFF-like silica, SPC/E water, OPLS-AA ethanol.
- **NVT**, **v-rescale thermostat, 300 K**.
- 11 λ windows: 0, 0.01, 0.02, 0.05, 0.10, 0.20, 0.40, 0.60, 0.80, 0.95, 1.0.
- **1 ps equilibration + 3 ps production per window**.
- `couple-intramol = no`; only silica–solvent nonbonded interactions scaled; soft-core LJ.
- BAR estimator (`gmx bar`).
- Sign: `ΔG_dec = G(λ=1) − G(λ=0)` = switching-off free energy;
  `ΔG_solv = −ΔG_dec`.

## Results
| EtOH mole fraction | ε_mix | ΔG_dec (kJ/mol) | error | ΔG_solv (kJ/mol) | CN Si–Owater | CN Si–Oethanol |
|---:|---:|---:|---:|---:|---:|---:|
| 0.0 | 78.4 | −197.47 | 32.99 | +197.47 | 1.43 | 0.00 |
| 0.2 | 54.19 | +404.10 | 21.33 | −404.10 | 0.80 | 0.02 |
| 0.4 | 41.42 | +536.09 | 21.63 | −536.09 | 0.50 | 0.03 |
| 0.6 | 33.53 | +564.34 | 16.10 | −564.34 | 0.43 | 0.05 |
| 0.8 | 28.17 | +603.05 | 4.03 | −603.05 | 0.05 | 0.08 |
| 1.0 | 24.30 | +466.04 | 8.26 | −466.04 | — | 0.09 |

## Trend and interpretation
- From 20% to 80% EtOH, ΔG_solv becomes increasingly negative as polarity decreases.
- **The 0% point is a clear outlier** (sign reverses); this is inconsistent with the smooth 0.2–1.0 branch and indicates endpoint/sampling instability. It must not be interpreted as physics.
- Si–Owater coordination falls sharply (1.43 → 0.05) while Si–Oethanol rises only slightly (0 → 0.09): the surface becomes **water-depleted / ethanol-wetted** at high EtOH.
- No true aggregation can form: one nanoparticle per periodic box. The **dispersion proxy** (solvent contacts) collapses at high EtOH, which is a **flocculation risk indicator**, not observed slurry formation.
- **No claim of a converged polarity trend** is made.

## Caveats
- 3 ps production/window; no MBAR; endpoint λ=0 under-resolved.
- The 0% result is an outlier and is retained only for transparency.
- Figures: `dg_vs_polarity_1200.{pdf,png}`, `cn_vs_composition_1200.{pdf,png}`, `rdf_six_1200.{pdf,png}`.
