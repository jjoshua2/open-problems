export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export T=${T:-../HEG2D-transfer}
export C=${C:-../HEG2D-density}
export B=${B:-../HEG2D-balance/balance}
export PYTHONPATH="$C:$T:${PYTHONPATH:-}"
