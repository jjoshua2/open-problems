#!/usr/bin/env bash
# Run from research/heg-periodic-fields. No original large banks needed.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_WAIT_POLICY=PASSIVE
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-16}
export PYTHONPATH=winding:spinsector:competition:lowq:spinfit:spectra:joint:response:exchange
mkdir -p work release/data
python3 release/build.py
run_trial() { nice -n 12 python3 release/run.py "$@"; }
fit_trial() { nice -n 12 python3 release/fit.py "$@"; }
case "${1:-all}" in
  checks) python3 release/check.py; python3 release/channels.py; python3 release/repair_cusp.py; exit ;;
  long3)
    run_trial longA pure --params fits1 --seed 431000 --burn 3000 --count 1152 --thin 6
    run_trial longB fixed --params fits1 --seed 432000 --burn 3000 --count 1152 --thin 6
    run_trial longC pure --params fits1 --seed 433000 --burn 3000 --count 1152 --thin 6
    exit ;;
  long2)
    for j in 0 1; do
        run_trial long1$j pure --n 128 --params x128_32_1$j --tw $j --partial --seed $((441000+100*j)) --burn 3000 --count 640 --thin 6
    done
    python3 release/phase.py long10 long11
    exit ;;
  all) ;;
  *) echo "Use checks, all, long3 or long2" >&2; exit 2 ;;
esac
run_trial pilot pure --burn 120 --count 48 --seed 321000
run_trial audit old --seed 321100 --burn 640 --count 224
run_trial raw fixed --seed 321200 --burn 640 --count 224
run_trial spin pure --seed 321300 --burn 640 --count 224
run_trial tri pure --n 64 --seed 321400 --burn 640 --count 224
for key in spin raw tri; do fit_trial "$key" "fit$key"; done
run_trial s1 pure --seed 322100 --burn 800 --count 272 --params fitspin
run_trial u1 fixed --seed 322200 --burn 800 --count 272 --params fitraw
run_trial t1 pure --n 64 --seed 322300 --burn 800 --count 272 --params fittri
for key in s1 u1 t1; do fit_trial "$key" "fit$key"; done
python3 release/transfer.py
run_trial s2 pure --params fits1 --seed 323100 --burn 1250 --count 448
run_trial u2 fixed --params fitu1 --seed 323200 --burn 1250 --count 448
run_trial confirm pure --params fits1 --seed 323300 --burn 1250 --count 448
python3 release/independent.py
run_trial frozen fixed --params fits1 --seed 326200 --burn 1250 --count 448
run_trial alternate pure --params block --seed 326100 --burn 800 --count 272
fit_trial s2 virtual virtual
python3 release/check.py
run_trial vtest pure --params virtual --seed 329100 --burn 1250 --count 448
python3 release/bridge.py
python3 release/channels.py
python3 release/repair_cusp.py
run_trial repair pure --params cusp54 --seed 331100 --burn 1000 --count 320
python3 release/bridge.py repair
run_trial repair2 pure --params cusp54 --seed 332100 --burn 1600 --count 448
python3 release/bridge.py repair2
for j in 0 1; do
    run_trial L1$j pure --n 128 --tw $j --params x128_32_1$j --burn 420 --count 96 --seed 32400$j
done
python3 release/mix.py t1 L10
for rs in 32 30 33 31; do
    run_trial T$rs pure --n 64 --rs $rs --params x64_${rs}_10 --burn 600 --count 192 --seed 3250$rs --partial
done
run_trial Trepeat pure --n 64 --rs 32 --params x64_32_10 --burn 1600 --count 416 --seed 330200 --partial
python3 release/phase.py T30 T31 T32 T33 L10 L11 Trepeat
python3 release/report.py
