#!/bin/bash
# Finalize Stage-A analysis for every COMPLETED condition, then refresh summaries.
# Safe to run repeatedly while the batch is still going: incomplete conditions are skipped.
set -u
REPO=/Users/bhumika/25MP014-solvation-free-energy
BASE="$REPO/simulations/silica/runs/conditions"

run_one() {
  local name="$1" logname="$2" dumpname="$3"
  local D="$BASE/$name"
  local L="$D/$logname"
  local T="$D/$dumpname"
  if [ ! -f "$L" ]; then echo "SKIP $name (no log)"; return; fi
  if ! grep -q "Total wall time:" "$L"; then echo "SKIP $name (incomplete)"; return; fi
  if [ ! -f "$T" ]; then echo "SKIP $name (no dump)"; return; fi
  if grep -q "ERROR" "$L"; then echo "WARN $name has ERROR lines"; fi
  ( cd "$REPO" && uv run python analysis/scripts/analyze_cond00.py "$L" "$T" "$name" >/dev/null )
  echo "OK $name"
}

for i in $(seq -w 0 10); do
  case "$i" in
    00) run_one cond00_purewater stageA_longer.log stageA_longer.lammpstrj ;;
    01) run_one cond01_EtOH1H2O9 cond01_longer.log cond01_longer.lammpstrj ;;
    02) run_one cond02_EtOH2H2O8 autoconv.log cond02_EtOH2H2O8.lammpstrj ;;
    03) run_one cond03_EtOH3H2O7 autoconv.log cond03_EtOH3H2O7.lammpstrj ;;
    04) run_one cond04_EtOH4H2O6 autoconv.log cond04_EtOH4H2O6.lammpstrj ;;
    05) run_one cond05_EtOH5H2O5 autoconv.log cond05_EtOH5H2O5.lammpstrj ;;
    06) run_one cond06_EtOH6H2O4 autoconv.log cond06_EtOH6H2O4.lammpstrj ;;
    07) run_one cond07_EtOH7H2O3 autoconv.log cond07_EtOH7H2O3.lammpstrj ;;
    08) run_one cond08_EtOH8H2O2 autoconv.log cond08_EtOH8H2O2.lammpstrj ;;
    09) run_one cond09_EtOH9H2O1 autoconv.log cond09_EtOH9H2O1.lammpstrj ;;
    10) if [ -f "$BASE/cond10_pureEtOH/cond10_retry.log" ]; then
          run_one cond10_pureEtOH cond10_retry.log cond10_retry.lammpstrj
        else
          run_one cond10_pureEtOH autoconv.log cond10_pureEtOH.lammpstrj
        fi ;;
  esac
done

cd "$REPO" || exit 1
uv run python analysis/scripts/consolidate_stageA.py
uv run python analysis/scripts/order_parameters.py
echo FINALIZE_DONE
