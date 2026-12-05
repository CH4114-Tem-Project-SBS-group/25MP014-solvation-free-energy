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

### Preferential Solvation in Water/Ethanol Mixtures

The eleven solvent compositions already simulated provide a direct way to test preferential solvation. For each mixture, compute the local ethanol mole fraction in the first solvation shell of the silica nanoparticle and compare it with the bulk composition.

Use the Si–O and Si–ethanol radial distribution functions to define the first shell, distinguishing water oxygen from ethanol oxygen by molecule type. Report the enrichment or depletion,

$$
\Delta x_\mathrm{EtOH} = x_\mathrm{EtOH}^\mathrm{shell} - x_\mathrm{EtOH}^\mathrm{bulk},
$$

and test whether the trend follows ideal mixing. Correlate the result with the RDFs and order parameters already extracted from the trajectories, and optionally estimate a Kirkwood–Buff integral as a consistency check.

The aim is to determine whether the nanoparticle surface preferentially adsorbs water or ethanol, whether the effect is strong enough to matter, and whether it helps explain the solvent dependence of the solvation free energy.

## 5. Reproducibility Checklist

- [ ] `environment.yml` pins the software environment.
- [ ] Input decks in `simulations/` reproduce production runs.
- [ ] Analysis scripts in `analysis/` regenerate every figure in `results/`.
- [ ] Data provenance noted in `data/README` (or a `data/` manifest).
