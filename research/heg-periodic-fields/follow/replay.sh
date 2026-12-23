#!/usr/bin/env bash
# Run at research/heg-periodic-fields. Work/ intermediates are regenerated CPU-only.
set -euo pipefail
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-16} OPENBLAS_NUM_THREADS=1 OMP_WAIT_POLICY=PASSIVE
if (( OMP_NUM_THREADS < 1 || OMP_NUM_THREADS > 16 )); then export OMP_NUM_THREADS=16; fi
export PYTHONPATH=follow:release:winding:spinsector:competition:lowq:spinfit:spectra:joint:response:exchange
mkdir -p work follow/data
cpu() { nice -n 12 python3 "$@"; }
case "${1:-all}" in
  all) bash release/replay.sh long3 ;;
  *) python3 release/build.py ;;
esac
bash follow/build.sh
case "${1:-all}" in
  verify)
    cpu follow/evaluate.py checkCharge 590100 768 charge full
    cpu follow/verify.py checkCharge charge
    cpu follow/evaluate.py checkRefine 590200 768 refine full
    cpu follow/verify.py checkRefine refine
    exit ;;
  sample128)
    # The archived parameters and predictor coefficients suffice.
    for tw in 0 1; do
      cpu follow/hungarian.py "$tw" 640 2
    done
    cpu follow/ordering.py extended640_10 extended640_11
    cpu follow/radial.py extended640_10 extended640_11
    exit ;;
  all) ;;
  *) echo 'Options are all, verify or sample128' >&2; exit 2 ;;
esac
# Rebuild just the missing earlier raw configurations, from archived parameters.
parent() {
    if [[ ! -e work/$1.npz ]]; then cpu release/run.py "$@"; fi
}
parent s2 pure --params fits1 --seed 323100 --burn 1250 --count 448
parent confirm pure --params fits1 --seed 323300 --burn 1250 --count 448
parent audit old --seed 321100 --burn 640 --count 224
parent T32 pure --n 64 --rs 32 --params x64_32_10 --burn 600 --count 192 --seed 325032 --partial
parent Trepeat pure --n 64 --rs 32 --params x64_32_10 --burn 1600 --count 416 --seed 330200 --partial
for j in 0 1; do
    parent L1$j pure --n 128 --tw $j --params x128_32_1$j --burn 420 --count 96 --seed 32400$j
done
cpu follow/evaluate.py long3
cpu follow/fit_charge.py
cpu follow/plasmon.py
cpu follow/waves.py
cpu follow/assign.py
cpu follow/evaluate.py chargeA 551000 448 charge full
cpu follow/refine.py
cpu follow/evaluate.py chargeB 552000 448 charge full
cpu follow/refine.py score
cpu follow/checks.py
cpu follow/verify.py chargeB charge
cpu follow/evaluate.py shortA 553000 384 charge short
cpu follow/verify.py shortA charge short
cpu follow/evaluate.py chargeC 554000 768 charge full
cpu follow/results.py
cpu follow/controls.py
cpu follow/cusp_bridge.py
cpu follow/hungarian.py 1
cpu follow/hungarian.py 0
cpu follow/evaluate.py shortB 555000 384 charge short
cpu follow/cusp_bridge.py B
cpu follow/evaluate.py refined 556000 512 refine full
cpu follow/verify.py refined refine
cpu follow/evaluate.py refined2 557000 512 refine full
cpu follow/finish.py
cpu follow/hungarian.py 1 224 1
cpu follow/ordering.py hung10 hung11 extended224_11
cpu follow/fixed.py
for rs in 30 31 33; do
    parent T$rs pure --n 64 --rs $rs --params x64_${rs}_10 --burn 600 --count 192 --seed 3250$rs --partial
done
cpu follow/radial.py
cpu follow/radial.py Trepeat T30 T31 T33 hung10 hung11 extended224_11
cpu follow/long.py
cpu follow/no_m.py hung10 hung11 extended224_11
cpu follow/validation.py
