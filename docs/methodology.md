# Methodology

## 1. Simulation System

- A single solute solvated in an explicit solvent box.
- Thermodynamic integration or alchemical transformation between decoupled and coupled states.
- Adequate sampling and error estimation.

## 2. Workflow

1. **System construction** — build the simulation cell and define interactions.
2. **Equilibration** — relax and equilibrate at the target state point(s).
3. **Production** — collect trajectories / observables with adequate sampling.
4. **Post-processing** — compute the observables listed below.
5. **Uncertainty** — estimate statistical error and check convergence.

## 3. Observables

| Parameter | Proposed investigation |
| --- | --- |
| Solvation free energy | Alchemical free-energy calculation (TI, FEP, BAR/MBAR) with convergence checks. |
| Molecular polarity | Effect of solute polarity and charge distribution on solvation. |
| Interactions | Decomposition into electrostatic and van der Waals contributions. |
| Order parameters | Radial distribution functions, coordination numbers and orientational order. |

## 4. Advanced Challenge

### Machine-Learning Potentials

Train a machine-learning potential independently, or apply an existing ML potential package, and assess its ability to reproduce solvation thermodynamics. Compare ML-based free energies and solvent structure with conventional force-field results.

## 5. Reproducibility Checklist

- [ ] `environment.yml` pins the software environment.
- [ ] Input decks in `simulations/` reproduce production runs.
- [ ] Analysis scripts in `analysis/` regenerate every figure in `results/`.
- [ ] Data provenance noted in `data/README` (or a `data/` manifest).
