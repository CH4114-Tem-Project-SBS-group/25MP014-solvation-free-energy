# Challenge: preferential solvation of the silica nanoparticle in water–ethanol mixtures

**Status:** structural analysis of the 11 classical compositions. The free-energy values
used in the final correlation are the **preliminary/unconverged** six-composition BAR
results and are labelled as such. No claim of a converged thermodynamic preferential
solvation coefficient is made.

---

## 1. The question

Bulk composition and bulk dielectric constant are not necessarily the environment seen by
the nanoparticle. If the hydroxylated silica surface preferentially adsorbs water, then in
an ethanol-rich mixture the particle can still be surrounded by a water-rich contact layer.
The challenge is therefore:

1. measure the local ethanol mole fraction in the first solvation shell of the silica
   nanoparticle, \(x_{\rm EtOH}^{\rm shell}\);
2. compare it with the bulk composition, \(x_{\rm EtOH}^{\rm bulk}\), through
   \(\Delta x = x_{\rm EtOH}^{\rm shell} - x_{\rm EtOH}^{\rm bulk}\);
3. test whether the interface follows ideal mixing (\(\Delta x = 0\));
4. correlate the result with the Si–O RDFs, the surface H-bond network, and the
   Stage-A order parameters;
5. estimate a Kirkwood–Buff-style integral as a consistency check;
6. ask whether the effect is large enough to explain the solvent dependence of the
   solvation free energy.

A positive \(\Delta x\) means ethanol enrichment; a negative \(\Delta x\) means water
enrichment.

---

## 2. Data and method

### 2.1 Trajectories

The classical GROMACS model was used: frozen ClayFF-like silica
(Si\(_{58}\)O\(_{146}\)H\(_{60}\), neutral, 60 Si–OH groups), SPC/E water, OPLS-AA ethanol;
NVT, v-rescale thermostat, 300 K, 1 fs.

All eleven compositions \(x_{\rm EtOH}=0.0,0.1,\ldots,1.0\) were analysed over **10 ps**.
Trajectories for 0.0, 0.1, 0.2 and 0.5 already existed; the missing compositions
(0.3, 0.7, 0.9) were energy-minimised and run for 10 ps, and the short 5 ps runs
(0.4, 0.6, 0.8, 1.0) were extended/restarted to 10 ps so that the comparison is internally
consistent. The first 2 ps were checked and not found to change the conclusions; all
frames are used below.

### 2.2 Definition of the first shell

For every composition, GROMACS RDFs were computed for:

- Si–O\(_{\rm water}\) (`name SI` vs `name OW`);
- Si–O\(_{\rm ethanol}\) (`name SI` vs `name OA`).

The total Si–O RDF has a broad first peak at 0.30–0.45 nm and a first minimum in the
range 0.39–0.49 nm across compositions (typically 0.45–0.50 nm for the mixtures). A
**common cutoff \(r_c = 0.50\) nm** was used for all mixtures, so that the
same shell is compared across compositions; the result was checked for
\(r_c = 0.40, 0.45, 0.50, 0.55, 0.60\) nm. The sign of \(\Delta x\) is unchanged over this
range (the magnitude decreases as the shell is widened into bulk-like solvent).

For each frame, the minimum-image distance of every water O and every ethanol O to the
nearest Si was computed. Molecules with distance \(< r_c\) were counted as first-shell
molecules:

\[
x_{\rm EtOH}^{\rm shell}=\frac{N_{\rm EtOH}^{\rm shell}}
{N_{\rm EtOH}^{\rm shell}+N_{\rm water}^{\rm shell}},
\qquad
\Delta x=x_{\rm EtOH}^{\rm shell}-x_{\rm EtOH}^{\rm bulk}.
\]

Uncertainties are block averages over four contiguous trajectory blocks. An internal
bulk reference was also computed from molecules farther than 0.60 nm from any Si;
this reference agrees with the nominal bulk composition to within 0.014 mole fraction,
which validates the shell count.

### 2.3 Surface hydrogen bonds

Surface H-bonds were counted with the same donor/acceptor definitions used earlier:

- silica OH \(\rightarrow\) water O;
- silica OH \(\rightarrow\) ethanol O;
- water H \(\rightarrow\) silica O;
- ethanol H \(\rightarrow\) silica O.

### 2.4 Kirkwood–Buff-style check

For each solvent, the running integral

\[
G_i(R)=4\pi\int_0^R [g_i(r)-1]\,r^2\,dr
\]

was evaluated from the Si–O RDFs. For a single finite nanoparticle in a finite box this is
**not** the rigorous thermodynamic KB integral; it is used only as a sign/trend
consistency check. Water excess corresponds to \(G_E-G_W<0\).

---

## 3. Results

### 3.1 Local composition and \(\Delta x\)

| \(x_{\rm EtOH}^{\rm bulk}\) | \(\varepsilon_{\rm mix}\) | CN Si–O\(_{\rm water}\) | CN Si–O\(_{\rm ethanol}\) | \(x_{\rm EtOH}^{\rm shell}\) | \(\Delta x\) | ethanol/water enrichment factor | \(x_{\rm EtOH}^{\rm far}\) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.0 | 78.4 | 2.18 | 0.00 | 0.000 | 0.000 | — | 0.000 |
| 0.1 | 64.1 | 1.75 | 0.18 | 0.091 \(\pm\) 0.007 | **−0.009 \(\pm\) 0.007** | 0.91 | 0.100 |
| 0.2 | 54.2 | 1.61 | 0.17 | 0.094 \(\pm\) 0.006 | **−0.106 \(\pm\) 0.006** | 0.41 | 0.206 |
| 0.3 | 47.0 | 1.17 | 0.22 | 0.160 \(\pm\) 0.006 | **−0.141 \(\pm\) 0.006** | 0.44 | 0.307 |
| 0.4 | 41.4 | 0.90 | 0.39 | 0.301 \(\pm\) 0.004 | **−0.099 \(\pm\) 0.004** | 0.65 | 0.404 |
| 0.5 | 37.1 | 0.95 | 0.38 | 0.287 \(\pm\) 0.004 | **−0.213 \(\pm\) 0.004** | 0.40 | 0.514 |
| 0.6 | 33.5 | 0.65 | 0.41 | 0.385 \(\pm\) 0.009 | **−0.215 \(\pm\) 0.009** | 0.42 | 0.610 |
| 0.7 | 30.6 | 0.43 | 0.55 | 0.562 \(\pm\) 0.009 | **−0.138 \(\pm\) 0.009** | 0.55 | 0.706 |
| 0.8 | 28.2 | 0.27 | 0.57 | 0.681 \(\pm\) 0.009 | **−0.119 \(\pm\) 0.009** | 0.53 | 0.806 |
| 0.9 | 26.1 | 0.11 | 0.59 | 0.842 \(\pm\) 0.004 | **−0.058 \(\pm\) 0.004** | 0.59 | 0.902 |
| 1.0 | 24.3 | 0.00 | 0.64 | 1.000 | 0.000 | — | 1.000 |

The ethanol/water enrichment factor is
\([x_{\rm shell}/(1-x_{\rm shell})]/[x_{\rm bulk}/(1-x_{\rm bulk})]\); values below 1 mean
ethanol is depleted relative to water.

**Key observations**

- \(\Delta x<0\) for **every mixture**: the first shell is always water-enriched relative
  to the bulk.
- The effect is already strong at 20% bulk ethanol: \(\Delta x=-0.106\), and the
  ethanol/water ratio in the shell is only 0.41 of the bulk ratio.
- The largest mole-fraction enrichment is at \(x_{\rm bulk}\approx0.5\)–0.6:
  \(\Delta x\approx-0.21\). At \(x=0.5\) the shell contains about 29% ethanol while the
  bulk is 50% ethanol; at \(x=0.6\) the shell contains about 39% ethanol while the bulk
  is 60% ethanol.
- At \(x=0.1\), \(\Delta x=-0.009\pm0.007\), i.e. **consistent with ideal mixing**
  (|z| \(\approx\) 1.2). From \(x=0.2\) onward, ideal mixing is rejected by more than
  10 standard errors.
- The internal far-field composition \(x_{\rm far}\) reproduces the nominal bulk
  composition to within 0.014, so the depletion is a local interfacial effect, not a
  box-wide composition error.

The \(x_{\rm shell}\) vs \(x_{\rm bulk}\) curve is below the ideal \(y=x\) line everywhere.
The shell becomes ethanol-majority only at

\[
x_{\rm bulk}\approx0.665,
\]

i.e. the surface remains water-wetted up to about **67% bulk ethanol**. Above that,
ethanol becomes the majority species in the first shell, but the shell is still
water-enriched relative to the bulk (e.g. at \(x_{\rm bulk}=0.8\),
\(x_{\rm shell}=0.68<0.8\)).

### 3.2 RDF evidence

The Si–O\(_{\rm water}\) RDF has its first peak around 0.33–0.37 nm and remains strong in
the mixtures; the Si–O\(_{\rm ethanol}\) RDF is strongly depleted at short range and only
approaches bulk-like values farther out. At \(x=0.5\), for example, \(g_{\rm Si-O_w}\)
reaches about 2.0 at 0.33 nm, while \(g_{\rm Si-O_E}\) is only about 0.4 at 0.4 nm.
This is the microscopic counterpart of the negative \(\Delta x\): water is the contact
species.

The effect is a **contact-layer effect**, not a thick water pool. The slab-resolved
composition profile shows ethanol depletion at 0.30–0.45 nm and recovery to the bulk
value by about 0.5–0.6 nm. The first-shell cutoff of 0.50 nm therefore captures the
physically relevant layer.

### 3.3 Surface hydrogen bonding and the water-to-ethanol crossover

| \(x_{\rm bulk}\) | Si–OH \(\rightarrow\) water | Si–OH \(\rightarrow\) ethanol | water share of Si–OH H-bonds | water H \(\rightarrow\) Si–O | ethanol H \(\rightarrow\) Si–O |
|---:|---:|---:|---:|---:|---:|
| 0.0 | 26.8 | — | 1.00 | 57.0 | — |
| 0.1 | 22.3 | 2.8 | 0.89 | 42.6 | 3.7 |
| 0.2 | 24.4 | 2.4 | 0.91 | 46.5 | 1.7 |
| 0.3 | 17.1 | 4.8 | 0.78 | 35.7 | 2.0 |
| 0.4 | 16.6 | 8.5 | 0.66 | 29.1 | 7.6 |
| 0.5 | 14.6 | 9.3 | 0.61 | 37.6 | 7.0 |
| 0.6 | 15.2 | 10.1 | 0.60 | 25.0 | 5.0 |
| 0.7 | 9.4 | 11.0 | 0.46 | 12.7 | 12.3 |
| 0.8 | 6.5 | 13.8 | 0.32 | 6.9 | 16.1 |
| 0.9 | 0.9 | 20.2 | 0.04 | 4.4 | 9.4 |
| 1.0 | — | 17.6 | — | — | 12.5 |

The water share of the silica–OH H-bonds closely tracks the water share of the first
shell, \(1-x_{\rm shell}\). The surface H-bond network switches from water-dominated to
ethanol-dominated at

\[
x_{\rm bulk}\approx0.67,
\]

essentially the same crossover as the composition curve. This is a genuine
solvochemical transition: below ~67% bulk ethanol the surface is water-wetted; above it
the surface is ethanol-wetted.

### 3.4 Kirkwood–Buff consistency check

For every mixture, \(G_E-G_W<0\) at \(R=1.2\) nm, i.e. the KB-style integral has the same
sign as \(\Delta x\) (water excess). Across the nine mixtures, the correlation between
\(\Delta x\) and \(G_E-G_W\) is Pearson \(r=0.82\) (Spearman 0.78). The running integral
does not plateau for all compositions (especially \(x=0.2\) and 0.5), so the absolute
magnitude is not meaningful; it is a **qualitative consistency check**, not a rigorous KB
thermodynamic result.

### 3.5 Correlation with Stage-A order parameters

The Stage-A ReaxFF set has 11 compositions, but it is not equilibrated (temperatures
400–680 K, low densities) and its oxygen atoms are not typed as water vs ethanol.
Its order parameters nevertheless show the expected bulk trend:

- Si–O coordination: 4.00 \(\rightarrow\) 1.89;
- O–O coordination: 11.35 \(\rightarrow\) 3.59;
- O–H coordination: 6.59 \(\rightarrow\) 2.31.

The correlation between these Stage-A parameters and the classical \(\Delta x\) is weak
(Pearson 0.24–0.45). This is not a physical test: the Stage-A trajectories are not
equilibrium and cannot resolve water/ethanol oxygen types. The classical surface H-bond
counts are the meaningful order parameters here, and they track \(x_{\rm shell}\).

### 3.6 Does preferential solvation explain the solvation free energy?

Using the six **preliminary** \(\Delta G_{\rm solv}\) values
(\(\Delta G_{\rm solv}=-\Delta G_{\rm dec}\)):

| descriptor | \(R^2\) vs \(\Delta G_{\rm solv}\) (all six) | \(R^2\) excluding \(x=0\) |
|---|---:|---:|
| bulk dielectric constant \(\varepsilon_{\rm mix}\) | 0.805 | 0.321 |
| local dielectric constant from \(x_{\rm shell}\) | 0.626 | 0.255 |
| first-shell \(x_{\rm EtOH}^{\rm shell}\) | 0.323 | 0.056 |
| bulk \(x_{\rm EtOH}^{\rm bulk}\) | 0.496 | 0.144 |

The local composition is **not** a better descriptor of the current \(\Delta G\) than the
bulk composition or bulk dielectric constant. In fact, the best linear descriptor is the
bulk dielectric constant, although that correlation is driven partly by the \(x=0\) point,
which is a known outlier (+197 kJ/mol; the sign is inconsistent with the other five
points). Once \(x=0\) is removed, all correlations are weak.

**Interpretation.** Preferential water adsorption is a robust structural effect, but it
does **not** by itself explain the solvent dependence of the preliminary \(\Delta G\).
Possible reasons are:

- the free-energy change is controlled by direct silica–ethanol interactions and by
  ethanol-induced disruption of the water network, not only by the contact-layer
  composition;
- the local dielectric constant is not a linear function of \(x_{\rm shell}\) in a
  molecular solvent;
- the preliminary \(\Delta G\) values are short-sampled and not converged, and the
  \(x=0\) point is an outlier. The correlation test is therefore **inconclusive**, not a
  refutation of local-composition effects.

The correct conclusion is: **the nanoparticle sees a water-rich local environment, so
bulk composition/polarity is not the right variable for interpreting \(\Delta G\); but the
present free-energy data are not good enough to establish a quantitative link.**

---

## 4. Is the effect strong enough to matter?

Yes, structurally:

- \(\Delta x\) reaches about **−0.21 mole fraction** near equimolar bulk composition.
- The ethanol/water ratio in the first shell is only about **0.40–0.44 of the bulk
  ratio** at \(x_{\rm bulk}=0.2\)–0.6, i.e. ethanol is depleted by a factor of ~2.3–2.5.
- The surface remains water-majority up to ~**67% bulk ethanol**.
- The surface H-bond network switches from water-dominated to ethanol-dominated at the
  same composition.

This is much larger than the statistical uncertainty (typically 0.004–0.009 in
\(\Delta x\)), so it is not a noise artifact.

However, it is a **contact-layer** effect, not a thick water pool: the slab profile
recovers to the bulk composition by ~0.5–0.6 nm.

### Solvochemical / slurry implications

- The normalized total solvent density in the first shell is 0.95–1.21 relative to the
  bulk expectation. There is **no evidence of a dry or strongly dewetted surface**.
- There is **one nanoparticle per periodic box**, so true aggregation or slurry
  formation cannot be observed in this model.
- The water-rich shell at low/intermediate ethanol and the ethanol-rich shell at high
  ethanol represent a **wettability transition** at \(x_{\rm bulk}\approx0.67\). In a real
  slurry this could affect dispersion/flocculation near the crossover, but the present
  simulation cannot demonstrate aggregation. This is a hypothesis, not an observed
  slurry.

---

## 5. Caveats

1. **Short trajectories:** 10 ps per composition. The first/second-half block means are
   stable, but system-to-system scatter is larger than the block error (e.g. the
   \(x=0.4\) and \(x=0.5\) points differ by ~0.11 in \(\Delta x\)). No independent
   replicates were run.
2. **Fixed cutoff:** \(r_c=0.50\) nm. The sign of \(\Delta x\) is robust for
   0.40–0.60 nm, but the magnitude depends on the cutoff because the shell boundary
   includes part of the second sub-shell.
3. **Finite box / one nanoparticle:** the KB integral is not rigorous; the far-field
   reference is only an internal consistency check.
4. **Frozen silica and classical force field:** the surface is rigid; cross-interactions
   were not independently benchmarked.
5. **Size/geometry vs energetics:** ethanol is larger than water, so part of the
   contact-layer depletion may be geometric/entropic rather than a purely energetic
   surface preference. The H-bond data and the persistence of water enrichment beyond the
   first contact layer support a real chemical preference, but the two contributions are
   not separated here.
6. **Stage A is not equilibrated:** its order parameters are qualitative only.
7. **\(\Delta G\) is preliminary and unconverged:** the six-composition BAR values have
   short sampling, the \(x=0\) point is an outlier, and no MBAR/overlap validation was
   performed for this set. The \(\Delta G\) correlation must not be presented as a
   converged result.

---

## 6. Bottom line

1. The hydroxylated silica nanoparticle **preferentially adsorbs water** from water–ethanol
   mixtures. \(\Delta x<0\) at every mixture composition; the effect is significant from
   \(x_{\rm bulk}=0.2\) onward and is consistent with ideal mixing only at \(x=0.1\).
2. The effect is **strong enough to matter**: up to ~0.21 mole fraction water enrichment,
   ethanol/water ratio in the shell ~0.4 of bulk near equimolar composition, and a
   water-to-ethanol surface H-bond crossover at \(x_{\rm bulk}\approx0.67\).
3. It is a **contact-layer** effect (recovering by ~0.5–0.6 nm), not a thick water pool,
   and there is no evidence of a dry/desolvated surface or aggregation in the single-NP
   box.
4. It **does not yet explain** the solvent dependence of the preliminary \(\Delta G\):
   local composition correlates less well with \(\Delta G\) than bulk composition or bulk
   dielectric constant, and the free-energy data are unconverged. The challenge does
   show that bulk polarity is not the local environment, so future converged \(\Delta G\)
   calculations should be analysed against \(x_{\rm shell}\) and local composition, not
   only against bulk \(\varepsilon\).

---

### Files

- `preferential_solvation.csv` — per-composition shell composition, CNs, \(\Delta x\),
  enrichment factor, KB integrals, z-scores.
- `surface_hbonds.csv` — surface H-bond counts.
- `preferential_solvation_with_hbonds.csv` — merged table.
- `cutoff_sensitivity.csv` — \(\Delta x\) for \(r_c=0.40\)–0.60 nm.
- `slab_composition.csv` — interfacial composition profile.
- `kb_integrals.csv` — running KB-style integrals.
- `summary.json` — key numbers.
- Figures: `delta_x_vs_bulk_1200.{pdf,png}`, `xshell_vs_bulk_1200.{pdf,png}`,
  `cn_vs_composition_1200.{pdf,png}`, `rdf_first_shell_1200.{pdf,png}`,
  `slab_profile_1200.{pdf,png}`, `surface_hbonds_1200.{pdf,png}`,
  `hb_water_fraction_1200.{pdf,png}`, `kb_running_1200.{pdf,png}`,
  `delta_x_vs_dGsolv_1200.{pdf,png}`.
