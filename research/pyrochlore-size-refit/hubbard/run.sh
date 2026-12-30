set -euo pipefail
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=8 OMP_WAIT_POLICY=PASSIVE
python hops.py 46025 46125
python compare.py fit
for seed in 46225 46325; do
    python draw.py 8 $seed 48 256 192
    python hops.py $seed
done
python compare.py eval
