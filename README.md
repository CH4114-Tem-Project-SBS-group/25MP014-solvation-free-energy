<div align="center">

<img src="assets/banner.svg" alt="Solvation Free Energy" width="100%" />

# Solvation Free Energy

**`25MP014`** · Free-Energy Calculations · Solvation

![Roll](https://img.shields.io/badge/roll-25MP014-28407D?style=flat-square) ![Private](https://img.shields.io/badge/visibility-private-E76051?style=flat-square) ![Status](https://img.shields.io/badge/status-scoping-A19D94?style=flat-square)

_Free-energy, polarity and structural order parameters for a solute in solution._

[Problem Statement](docs/problem-statement.md) ·
[Methodology](docs/methodology.md) ·
[Analysis](docs/analysis.md) ·
[Software](docs/software.md) ·
[Timeline](docs/timeline.md) ·
[References](docs/references.md)

</div>

---

> **Solvation, Quantified!**

## Overview

The free energy of solvation governs solubility, partitioning, reaction rates and binding. This project computes the solvation free energy of a chosen solute using alchemical and/or thermodynamic-integration methods, and connects the result to the underlying solute–solvent interactions.

Molecular polarity, the balance of electrostatic and van der Waals interactions, and structural order parameters are used to explain the computed free energies. The project develops a reproducible free-energy workflow together with careful convergence analysis.

## Research Objectives

- Compute the solvation free energy of a selected solute.
- Relate free energy to molecular polarity and solute–solvent interactions.
- Identify structural order parameters that report on the solvation shell.
- Establish a converged and reproducible free-energy protocol.

## Analysis Plan

| Parameter | Proposed investigation |
| --- | --- |
| Solvation free energy | Alchemical free-energy calculation (TI, FEP, BAR/MBAR) with convergence checks. |
| Molecular polarity | Effect of solute polarity and charge distribution on solvation. |
| Interactions | Decomposition into electrostatic and van der Waals contributions. |
| Order parameters | Radial distribution functions, coordination numbers and orientational order. |

> **Note on terminology.** Observables are defined for the specific system and
> theoretical framework chosen here; the table above fixes the intended
> direction of the analysis, not the final mathematical definitions.

## Simulation System

- A single solute solvated in an explicit solvent box.
- Thermodynamic integration or alchemical transformation between decoupled and coupled states.
- Adequate sampling and error estimation.

## Software

- GROMACS
- LAMMPS
- Any other suitable molecular simulation package.

## Advanced Challenge

### Preferential Solvation in Water/Ethanol Mixtures

The eleven solvent compositions already simulated provide a direct way to test preferential solvation. For each water/ethanol mixture, compute the local ethanol mole fraction in the first solvation shell of the silica nanoparticle and compare it with the bulk composition.

Use the Si–O and Si–ethanol radial distribution functions to define the first shell, distinguishing water oxygen from ethanol oxygen by molecule type. Report the enrichment or depletion,

$$
\Delta x_\mathrm{EtOH} = x_\mathrm{EtOH}^\mathrm{shell} - x_\mathrm{EtOH}^\mathrm{bulk},
$$

and test whether the trend follows ideal mixing. Correlate the result with the RDFs and order parameters already extracted from the trajectories. As an optional consistency check, estimate a Kirkwood–Buff integral from the RDFs.

The challenge is to determine whether the nanoparticle surface preferentially adsorbs water or ethanol, whether the effect is strong enough to matter, and whether it helps explain the solvent dependence of the solvation free energy.

## Consolidated Problem Statement

> Investigate the solvation free energy of a selected molecule using molecular simulation. Relate the free energy to molecular polarity, solute–solvent interactions and suitable structural order parameters. As an advanced challenge, quantify preferential solvation of the silica nanoparticle in water/ethanol mixtures by comparing the local solvent composition in its first solvation shell with the bulk composition, and test whether the observed enrichment or depletion follows ideal mixing.

## Repository Structure

```
25MP014-solvation-free-energy/
├── README.md                 # this file
├── ACCESS.md                 # access + contribution model
├── environment.yml           # reproducible software environment
├── docs/                     # problem statement, methodology, timeline, references
├── simulations/              # input decks and run scripts (LAMMPS / GROMACS / DFT)
├── analysis/                 # post-processing and analysis scripts
├── notebooks/                # exploratory notebooks
├── data/                     # raw and processed data (heavy files not committed)
└── results/                  # figures and tables (regenerated, not committed)
```

## Access & Contribution

This repository is **private** and **view-only** for group members. Members can
read, clone and discuss the work; write access is reserved for the project owner
and the organisation maintainer. See [ACCESS.md](ACCESS.md) for details.

<div align="center">
<sub>CH4114 · SBS Group · 25MP014</sub>
</div>
