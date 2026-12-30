#!/usr/bin/env bash
# From research/heg-periodic-fields. Read archived data by default.
set -euo pipefail
source flex24/env.sh
export PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=dilation33:range12:$PYTHONPATH
case "${1:-check}" in
  check)
    run_heg dilation33/discrete.py
    run_heg dilation33/ledger33.py --local 0 1 2 --order 0 1 2 --bridge
    exit ;;
  measure)
    if [[ -e dilation33/data/study.json ]] || compgen -G 'dilation33/data/*.json' >/dev/null; then
        echo 'Use a fresh disposable copy with an empty dilation33/data directory.' >&2
        exit 2
    fi ;;
  *) echo 'Use check or measure [directory of 32 donor NPZs]' >&2; exit 2 ;;
esac

stage() { bash dilation33/run.sh "$@"; }
stage build
for i in 0 2; do stage sample carry "$i" 64 128; done
for i in 0 1; do stage sample carry "$i" 64 128 --production; done
stage tails carry 0 1
stage fit 64 128
stage sample carry 2 64 128 --production
stage tails carry 2
stage holdout 2 64 128
for i in 0 2; do stage sample local "$i" 64 128; done
run_heg dilation33/discrete.py --save
for i in 0 2 1; do
    stage sample local "$i" 64 128 --production
    stage tails local "$i"
    stage structure "$i"
done
run_heg dilation33/refine.py
run_heg dilation33/balance33.py
opts=()
if [[ -n "${2:-}" ]]; then
    stage dilate "$2" 64 128
    opts+=(--bridge)
fi
stage report --local 0 1 2 --order 0 1 2 --write "${opts[@]}"
