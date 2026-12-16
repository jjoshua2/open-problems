set -eu
export NUMBA_NUM_THREADS=7 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
s=114_P_57_57_50_density
python large.py "$s"
python sample.py "$s"
python layers.py "$s"
python check.py "$s"
