#!/bin/bash
# Run a simulation queue (jobs.conf, see lane.sh) as systemd user units that
# start again at every boot, one lane per CPU group.
#
#   queue.sh install JOBS_CONF            write ~/.config/systemd/user/simq-<name>@.service
#   queue.sh start   JOBS_CONF [CPUSET..] enable + start lanes (default: one per L3 group)
#   queue.sh stop    JOBS_CONF            stop + disable this queue's lanes (jobs resume later)
#   queue.sh status  JOBS_CONF            lanes, then done / RUNNING / FAILED / queued per job
#
# <name> is QUEUE_NAME, or else the name of the git repository (or directory)
# holding JOBS_CONF.  install bakes the current PATH, LD_LIBRARY_PATH,
# PYTHONPATH and PYTHON into the unit, because the systemd user manager does
# not read shell profiles.  Boot-time start needs "loginctl enable-linger".
set -u
HERE=$(dirname "$(readlink -f "$0")")
cmd=${1:?usage: queue.sh install|start|stop|status JOBS_CONF [CPUSET...]}
CONF=$(readlink -f "${2:?jobs.conf path missing}"); shift 2
BASE=$(dirname "$CONF"); STATE=$BASE/.queue; mkdir -p "$STATE"
top=$(git -C "$BASE" rev-parse --show-toplevel 2>/dev/null || echo "$BASE")
NAME=${QUEUE_NAME:-$(basename "$top" | tr -c 'a-zA-Z0-9-\n' '-')}
UNIT="simq-$NAME@"
inst() { echo "$UNIT$(systemd-escape "$1").service"; }
l3groups() { for c in /sys/devices/system/cpu/cpu[0-9]*; do for i in "$c"/cache/index*; do
               [[ $(cat "$i/level" 2>/dev/null) == 3 ]] && cat "$i/shared_cpu_list"; done; done | sort -u -V; }

case $cmd in
  install)
    mkdir -p ~/.config/systemd/user
    {
      echo "# simulation queue $CONF, one lane per instance (%I = CPU list)"
      echo "[Unit]"
      echo "Description=Simulation queue $NAME, lane on CPUs %I"
      echo
      echo "[Service]"
      echo "Type=simple"
      echo "ExecStart=$HERE/lane.sh $CONF %I"
      echo "Environment=\"PATH=$PATH\""
      [[ -n ${LD_LIBRARY_PATH:-} ]] && echo "Environment=\"LD_LIBRARY_PATH=$LD_LIBRARY_PATH\""
      [[ -n ${PYTHONPATH:-} ]] && echo "Environment=\"PYTHONPATH=$PYTHONPATH\""
      [[ -n ${PYTHON:-} ]] && echo "Environment=\"PYTHON=$PYTHON\""
      echo "Restart=on-failure"
      echo "RestartSec=120"
      echo
      echo "[Install]"
      echo "WantedBy=default.target"
    } > ~/.config/systemd/user/"$UNIT".service
    systemctl --user daemon-reload
    echo "installed $UNIT.service"
    [[ $(loginctl show-user "$USER" -p Linger 2>/dev/null) == Linger=yes ]] ||
      echo "note: lingering is off; lanes will not start at boot until 'loginctl enable-linger $USER'"
    ;;
  start)
    if (($#)); then lanes=("$@"); else mapfile -t lanes < <(l3groups); fi
    printf "%s\n" "${lanes[@]}" > "$STATE/lanes"
    for l in "${lanes[@]}"; do systemctl --user enable --now "$(inst "$l")" 2>&1 | grep -v "^Created symlink" || true; done
    echo "started ${#lanes[@]} lane(s): ${lanes[*]}"
    ;;
  stop)
    while read -r l; do systemctl --user disable --now "$(inst "$l")" 2>&1 | grep -v "^Removed" || true; done < "$STATE/lanes"
    ;;
  status)
    [[ -f $STATE/lanes ]] && while read -r l; do
      printf "lane %-14s %s\n" "$l" "$(systemctl --user is-active "$(inst "$l")")"; done < "$STATE/lanes"
    grep -v -E '^\s*(#|$)' "$CONF" | while read -r name dir ranks rest; do
      st=queued
      [[ -e $STATE/$name.fails ]] && st="failed x$(cat "$STATE/$name.fails")"
      [[ -e $STATE/$name.done ]] && st=done
      [[ -e $STATE/$name.lock ]] && ! flock -n "$STATE/$name.lock" true && st=RUNNING
      last=""
      [[ -f $BASE/$dir/log.lammps ]] && last=$(grep -v -E '^\s*$' "$BASE/$dir/log.lammps" | tail -1 | cut -c1-60)
      printf "%-12s %-10s %s\n" "$name" "$st" "$last"
    done
    ;;
  *) echo "unknown command $cmd" >&2; exit 2 ;;
esac
