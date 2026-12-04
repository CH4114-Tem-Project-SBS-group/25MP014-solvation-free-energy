# Speaker notes / Q&A defence (4 marks)

Keep to ~6–7 min total; ~40 s per slide.

## 1 Title
Name, roll 25MP014. One line: "I built a silica-in-water/ethanol workflow, validated its structure, mapped composition effects, and designed the free-energy stage — while being explicit about what is not yet converged."

## 2 Problem & objectives
Core question: how does solvent composition control solvation free energy and interfacial structure of an amorphous hydroxylated SiO2 nanoparticle?
Say plainly: this talk reports workflow + preliminary structure, not a free-energy number.

## 3 System & workflow
Cristobalite → ReaxFF melt/quench → spherical cut + OH passivation → 11 mixtures → equilibration → λ-TI.
Engine: LAMMPS ReaxFF/QEq, 0.1 fs; Apple M4, 10 MPI ranks (no usable GPU path for ReaxFF).

## 4 Validation
Si–O 1.57 vs 1.61 Å (−2.3%); O–H +11%; Si–O–Si −1.3%; Si–Si −10.9%.
Defend: structural benchmark only; single snapshot; no free-energy benchmark yet.

## 5 Primary result I
Heatmap: colour = z-score across mixtures, annotation = raw value.
Trend: temperature/density drift and Si 4-coordination collapse with EtOH.
Defend: this is preliminary; conditions are not converged, so the gradient mixes physics with artefacts.

## 6 Primary result II
Contour of cumulative Si–O coordination CN(r) vs EtOH fraction.
Silica-O CN 4.0 (water) → 2.2 (90% EtOH). The first shell weakens continuously.
Defend: CN(r) avoids finite-size RDF normalisation problems.

## 7 Critical analysis
Physical picture: ethanol dilutes water's H-bond network and competes for the silica surface; tetrahedral coordination is disrupted.
But: CN anti-correlates with T (r≈−0.9); sparse packing (ρ≈0.33), T drifts 425–680 K, ReaxFF unvalidated, pure EtOH NaN.
Direct answer: composition does reshape the shell, but these runs cannot separate physics from equilibration artefacts → no defensible ΔG.

## 8 Exploratory extension
10 usable mixtures × 21 λ = 210 TI windows (pure EtOH excluded); scale solute↔solvent only; TI + BAR/MBAR cross-check; deliverable = ΔG heatmap.
Status: designed + scaffolded; requires validated FF + converged Stage A.

## 9 Conclusions
Three takeaways + next steps. Thank audience.

## Likely questions
- **Why 11 mixtures?** Full composition sweep water→ethanol; 10% steps.
- **Why ReaxFF?** Reactive Si–O–H chemistry; caveat: unvalidated for ethanol mixtures.
- **Why no GPU?** This LAMMPS build has no KOKKOS/GPU backend for ReaxFF; Metal unsupported; CPU MPI saturated 10 cores.
- **Why is T > 300 K?** Sparse packing + short equilibration; NPT thermostat cannot compensate instantly; not converged.
- **Why is pure EtOH NaN?** Numerical instability in that trajectory; excluded, reported honestly.
- **Is ΔG trustworthy?** No — and the slides say so. The TI stage is designed, not executed.
- **What would you do first?** Density-matched packing + longer NPT, then validate FF, then run 231 TI windows.
