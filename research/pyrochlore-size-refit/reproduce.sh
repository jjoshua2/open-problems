#!/bin/bash
# Execute from a throwaway copy. Requires the verifier package on PYTHONPATH for export.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=8
out=$(mktemp -d)
cp *.cpp *.hpp *.py *.sh *.sha256 PLAN.md 96.npz 108.npz pyrochlore*json fit*.json ablation*.npz "$out"
cd "$out"
echo "Working directory $out"
bash build.sh
for n in 96 108;do python sample.py $n $((391000+n)) 8 8 sanity$n;done
python check.py sanity
bash train.sh
python check.py train
# Keep the archived coefficients for evaluation even if arithmetic differs.
mkdir refit
cp fit.py sample.py train*.npz 96.npz 108.npz refit/
(cd refit && python fit.py 96 108)
bash test.sh
python assess.py 96 108
# Retain the first discrepancy. Run the stable replay separately.
python check.py test1- test2- || test -s checks-test1-.json
python replay.py
bash confirm.sh
python influence.py
bash host.sh
python export.py
