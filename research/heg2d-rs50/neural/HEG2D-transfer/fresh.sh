set -eu
export NUMBA_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
( python fresh.py 74_P_37_37_50 && python fresh.py 37_P_37_0_40 ) &
pid=$!
python fresh.py 37_P_37_0_75
python fresh.py 42_P_21_21_50
wait "$pid"
