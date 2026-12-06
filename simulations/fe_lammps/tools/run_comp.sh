#!/bin/bash
# Idempotent, resumable runner for ONE composition of fe_silica_solvation.lmp.
#   cd runs/fe_lammps/cond05 && ../../../simulations/fe_lammps/tools/run_comp.sh 5 [extra lmp args]
# Environment: NP (MPI ranks, default 8), CPUSET (CPU list; one rank pinned per core),
#              LMP (default lmp), MPIRUN (default mpirun), LMP_SUFFIX (e.g. omp)
# finished (log line "DONE")  -> exit 0 immediately
# restart.job.a/b present      -> trim outputs after the newest readable one, resume
# otherwise                    -> fresh start
# exit 0 only when the log contains DONE; exit 3 if restart files exist but none can be read
set -u
shopt -s nullglob
HERE=$(dirname "$(readlink -f "$0")"); FE=$(dirname "$HERE")
COMP=${1:?usage: run_comp.sh COMP [lmp args]}; shift
NP=${NP:-8}; LMP=${LMP:-lmp}; MPIRUN=${MPIRUN:-mpirun}; PY=${PYTHON:-python3}
finished() { grep -q "^DONE" log.lammps 2>/dev/null; }
finished && { echo "comp $COMP finished already"; exit 0; }

expand() { local p c; for p in ${1//,/ }; do
             if [[ $p == *-* ]]; then for ((c = ${p%-*}; c <= ${p#*-}; c++)); do echo "$c"; done; else echo "$p"; fi
           done; }
pin_list() {   # CPUSET NP -> one rank per physical core first, then SMT siblings
  local cpus first=() all=() p c s
  cpus=($(expand "$1"))
  for c in "${cpus[@]}"; do
    s=" $(expand "$(cat "/sys/devices/system/cpu/cpu$c/topology/thread_siblings_list")" | tr '\n' ' ')"
    for p in $s; do [[ " ${cpus[*]} " == *" $p "* ]] && break; done
    [[ $p == "$c" ]] || continue
    first+=("$c"); all+=("$c")
    for p in "${cpus[@]}"; do [[ $p != "$c" && $s == *" $p "* ]] && all+=("$p"); done
  done
  if (($2 <= ${#first[@]})); then echo "${first[@]:0:$2}"; else echo "${all[@]:0:$2}"; fi
}
if [[ $NP == auto ]]; then   # one rank per physical core of CPUSET
  NP=$(for c in $(expand "${CPUSET:?NP=auto needs CPUSET}"); do cut -d, -f1 < /sys/devices/system/cpu/cpu$c/topology/thread_siblings_list | cut -d- -f1; done | sort -u | wc -l)
fi
run=("$MPIRUN" -np "$NP" --bind-to none --oversubscribe)
if [[ -n ${CPUSET:-} ]]; then
  export PIN_CPUS; PIN_CPUS=$(pin_list "$CPUSET" "$NP")
  run+=("$HERE/pin_rank.sh"); echo "$NP ranks pinned to CPUs $PIN_CPUS"
fi
run+=("$LMP" -screen none ${LMP_SUFFIX:+-sf $LMP_SUFFIX})
[[ ${LMP_SUFFIX:-} == omp ]] && run+=(-pk omp 1)
args=(-var comp "$COMP" -var inp "$FE/inputs")

best=; bstep=-1; rst=(restart.job.[ab]); probed=0
for f in "${rst[@]}"; do
  rm -f rstep.out
  if "$LMP" -screen none -log none -var f "$f" -in "$HERE/rstep.lmp" > /dev/null 2>&1 && [[ -s rstep.out ]]; then
    probed=1; s=$(awk '/RSTEP/{print $2}' rstep.out)
    ((s > bstep)) && { bstep=$s; best=$f; }
  fi
done
rm -f rstep.out
if ((${#rst[@]})) && [[ -z $best ]]; then
  echo "restart files ${rst[*]} exist but none could be read; not starting fresh" >&2; exit 3
fi
if [[ -n $best ]]; then
  echo "$(date '+%F %T') comp $COMP: resume from $best at step $bstep"
  "$PY" "$HERE/trim_outputs.py" "$bstep" || exit 3
  "${run[@]}" -log none -in "$FE/fe_silica_solvation.lmp" "${args[@]}" -var resume "$best" "$@"
else
  echo "$(date '+%F %T') comp $COMP: fresh start"
  "${run[@]}" -in "$FE/fe_silica_solvation.lmp" "${args[@]}" "$@"
fi
finished
