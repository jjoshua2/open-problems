export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=2
export T=${T:-../HEG2D-transfer}
export C=${C:-../HEG2D-density}
export E=${E:-../HEG2D-expansion}
export B=${B:-../HEG2D-balance/balance}
export PYTHONPATH="$C:$E:$T:${PYTHONPATH:-}"
export S=${S:-../HEG2D-curvature}
