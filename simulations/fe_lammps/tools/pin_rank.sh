#!/bin/bash
# Pin Open MPI local rank i to the i-th entry of PIN_CPUS, then run the command.
#   PIN_CPUS="8 9 10 ..."        one CPU per rank
#   PIN_CPUS="8,24 9,25 ..."     a CPU group per rank (hybrid MPI + OpenMP)
# Used by run_lammps.sh:  mpirun --bind-to none pin_rank.sh lmp ...
groups=($PIN_CPUS)
r=${OMPI_COMM_WORLD_LOCAL_RANK:-0}
exec taskset -c "${groups[r % ${#groups[@]}]}" "$@"
