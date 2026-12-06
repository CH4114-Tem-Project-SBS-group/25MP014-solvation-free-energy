#!/bin/bash
# Run one chain of a composition; the chains of a composition run in parallel.
#   run_chain.sh COMP q              stage A (or reuse stageA.data) + windows 0 .. QLAST (default 12:
#                                    the coupled and charge windows, Ns + Nq - 1)
#   run_chain.sh COMP v FIRST LAST   vdW windows FIRST .. LAST, starting from ../q/stageA.data
# Run inside condNN/q, condNN/v1, condNN/v2 ... (used here: v1 = 13..22, v2 = 23..32).
set -u
HERE=$(dirname "$(readlink -f "$0")")
COMP=${1:?usage: run_chain.sh COMP q | run_chain.sh COMP v FIRST LAST}; CH=${2:?q|v}
case $CH in
  q) exec "$HERE/run_comp.sh" "$COMP" -var wmax "${QLAST:-12}" ;;
  v) FIRST=${3:?FIRST}; LAST=${4:?LAST}
     until [[ -s ../q/stageA.data ]] && grep -q -E "^STAGE A (done|skipped)" ../q/log.lammps 2>/dev/null; do
       sleep 30; done
     exec "$HERE/run_comp.sh" "$COMP" -var wfirst "$FIRST" -var wmax "$LAST" -var sA ../q/stageA.data ;;
  *) echo "chain must be q or v" >&2; exit 2 ;;
esac
