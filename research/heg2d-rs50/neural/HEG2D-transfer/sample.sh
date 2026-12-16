set -eu
export NUMBA_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for s in 42_P_21_21_50 58_P_29_29_50 74_P_37_37_50;do python draw.py "$s"; done &
pid=$!
for s in 21_P_21_0_75 37_P_37_0_40 37_P_37_0_75;do python draw.py "$s"; done
wait "$pid"
