# Silica nanoparticle workflow

`SINP .py` builds an amorphous, hydroxylated SiO₂ nanoparticle in two stages:

1. **Bulk:** CIF → periodic supercell → ReaxFF melt/quench → amorphous SiO₂.
2. **Particle:** spherical cut → tetrahedral surface passivation → ReaxFF relaxation.

The two required inputs are included here:

- `SiO2-Cristobalite.cif` — cristobalite, COD 9001578 (Downs & Palmer, *Am. Mineral.* **79**, 9–14, 1994). Public domain. Source: <https://www.crystallography.net/cod/9001578.html>.
- `ffield.reax.SiOH` — Si/O/H ReaxFF parameter set (2019), as distributed with LAMMPS ReaxFF examples. Copy obtained from <https://github.com/mammasmias/ARTn-Plugin/tree/master/examples/Oxydation.ReaxFF.LAMMPS.d>.

## Requirements

- Python 3 with ASE and NumPy
- LAMMPS built with the `REAXFF` package
- A ReaxFF-capable `lmp`/`lmp_mpi` binary

Install the Python side with:

```bash
conda env create -f environment.yml
conda activate ch4114
```

## Run

From a clean run directory:

```bash
# 1. Build the periodic crystal seed and the melt/quench input
python "../SINP .py" prepare-bulk \
  --cif SiO2-Cristobalite.cif \
  --reaxff ffield.reax.SiOH \
  --repeat 4

# 2. Melt, quench and equilibrate the bulk (700k steps at 0.1 fs)
mpirun -np 8 lmp -in 01_melt_quench_silica.in -log melt_quench.log

# 3. Cut and passivate the nanoparticle
python "../SINP .py" make-np \
  --bulk amorphous_silica_bulk.data \
  --reaxff ffield.reax.SiOH \
  --radius 8.5 --vacuum 15

# 4. Relax the nanoparticle
mpirun -np 8 lmp -in 02_relax_silica_np.in -log relax_np.log
```

## Notes

- The default `--repeat 4` cell is about 20 × 20 × 28 Å. The default particle
  radius is therefore **8.5 Å** (1.7 nm diameter). `make-np` refuses a radius
  that does not satisfy `2*radius < smallest cell edge`, because periodic images
  would otherwise be wrapped into the particle.
- For a larger particle, rebuild the bulk with a larger `--repeat` first. A
  4 nm diameter particle needs a cell edge above 40 Å, i.e. `--repeat 9` for
  this CIF, and a substantially longer melt/quench.
- Surface Si with 0–3 Si–O bonds is completed with the appropriate number of
  OH groups; one-coordinate surface O is protonated; detached zero-coordinate
  O is removed.
- The ASE LAMMPS writer is forced to re-type appended surface atoms, avoiding
  the type-0 atoms produced by the original version.
