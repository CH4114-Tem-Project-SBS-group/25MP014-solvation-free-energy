#!/bin/bash
# One execution lane of a simulation queue.
#   lane.sh JOBS_CONF CPUSET
# Works through JOBS_CONF from the top, one job at a time: the first job that
# is neither finished nor claimed by another lane.  A job line is
#   name  directory  ranks  [command ...]          (command defaults to ./run.sh)
# The command runs in <directory> (relative to the conf file's directory) with
# NP=<ranks> and CPUSET=<this lane's CPUs> in its environment.  It must be
# idempotent: exit 0 at once if the job already finished, resume from its
# checkpoint if there is one, otherwise start fresh -- and exit 0 only when the
# job is complete (see run_lammps.sh).
# Claims are flock locks in .queue/ next to the conf file.  The job inherits the
# lock, so it is held until the last of its processes exits, and the kernel
# drops it if the machine dies.  A job that fails 3 times is skipped (delete
# .queue/<name>.fails to retry it).
set -u
CONF=$(readlink -f "$1"); export CPUSET=$2
BASE=$(dirname "$CONF"); STATE=$BASE/.queue; mkdir -p "$STATE"
say() { echo "$(date '+%F %T') lane $CPUSET: $*"; }
while true; do
  mapfile -t jobs < <(grep -v -E '^\s*(#|$)' "$CONF")
  ran=0
  for line in "${jobs[@]}"; do
    read -r name dir ranks cmd <<< "$line"
    [[ -e $STATE/$name.done ]] && continue
    fails=$(cat "$STATE/$name.fails" 2>/dev/null || echo 0)
    ((fails >= 3)) && continue
    exec 9>"$STATE/$name.lock"
    flock -n 9 || { exec 9>&-; continue; }        # the other lane has it
    say "start $name ($ranks ranks): ${cmd:-./run.sh}"
    (cd "$BASE/$dir" && NP=$ranks bash -c "${cmd:-./run.sh}" < /dev/null)
    rc=$?
    exec 9>&-
    if ((rc == 0)); then touch "$STATE/$name.done"; say "done $name"
    else echo $((fails + 1)) >| "$STATE/$name.fails"; say "FAILED $name (rc $rc, attempt $((fails + 1)))"; fi
    ran=1
    break                                          # back to the top: highest priority first
  done
  ((ran)) || break
done
say "nothing left to run"
