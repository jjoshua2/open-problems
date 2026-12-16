set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=4
( python train.py 57_P_57_0_75 && python train.py 69_P_69_0_75 ) &
pid=$!
python train.py 58_P_29_29_30
python train.py 74_P_37_37_30
wait "$pid"
