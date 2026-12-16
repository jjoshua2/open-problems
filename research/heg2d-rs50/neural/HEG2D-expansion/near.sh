set -eu
export NUMBA_NUM_THREADS=3 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
s=${1:-90_P_45_45_30_near}
python large.py "$s"
python sample.py "$s"
python layers.py "$s"
python check.py "$s"
