#!/bin/bash
set -u
BASE=/Users/bhumika/25MP014-solvation-free-energy/simulations/silica/runs/conditions
for name in cond02_EtOH2H2O8 cond03_EtOH3H2O7 cond04_EtOH4H2O6 cond05_EtOH5H2O5 cond06_EtOH6H2O4 cond07_EtOH7H2O3 cond08_EtOH8H2O2 cond09_EtOH9H2O1 cond10_pureEtOH; do
  D="$BASE/$name"
  DATA=$(ls "$D"/*.data 2>/dev/null | grep -v final | head -1)
  if [ -z "$DATA" ]; then echo "NO DATA $name"; continue; fi
  cp /Users/bhumika/25MP014-solvation-free-energy/downloads/forcefields/ffield.reax "$D/ffield.reax"
  cat > "$D/in.autoconv" <<EOF
units real
atom_style charge
boundary p p p
read_data $(basename "$DATA")
pair_style reaxff NULL
pair_coeff * * ffield.reax Si O H C
neighbor 2.0 bin
neigh_modify every 10 delay 0 check yes
fix qeq all qeq/reaxff 1 0.0 10.0 1.0e-6 reaxff
timestep 0.1
thermo 500
thermo_style custom step temp press pe ke etotal density vol
min_style cg
minimize 1.0e-4 1.0e-6 2000 20000
velocity all create 300.0 777 mom yes rot yes dist gaussian
fix npt all npt temp 300.0 300.0 100.0 iso 1.0 1.0 1000.0
run 20000
unfix npt
fix nvt all nvt temp 300.0 300.0 100.0
dump trj all custom 500 ${name}.lammpstrj id type element x y z
dump_modify trj element Si O H C
run 5000
EOF
  echo "=== START $name ($(basename "$DATA")) $(date) ==="
  ( cd "$D" && mpirun -np 10 /opt/homebrew/bin/lmp_mpi -in in.autoconv -log autoconv.log ) > "$D/autoconv.stdout" 2>&1
  echo "=== END $name rc=$? $(date) ==="
done
echo ALL_DONE
