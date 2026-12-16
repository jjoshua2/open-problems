set -eu
export OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=3 OMP_NUM_THREADS=1
for s in 90_P_45_45_30 114_P_57_57_50 113_P_113_0_75; do
 python large.py "$s"
 python sample.py "$s"
done
