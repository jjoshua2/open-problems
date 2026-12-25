#!/bin/bash
export OMP_NUM_THREADS=${T:-4} OPENBLAS_NUM_THREADS=${T:-4} MKL_NUM_THREADS=${T:-4} NUMBA_NUM_THREADS=${T:-4}
export JAX_SKIP_CUDA_CONSTRAINTS_CHECK=1 JAX_PLATFORMS=cpu CUDA_VISIBLE_DEVICES=""
exec /usr/bin/time -f "[r4] %e s wall, %U s user, %M kB peak" taskset -c ${C:-6,8,12,14} "$@"
