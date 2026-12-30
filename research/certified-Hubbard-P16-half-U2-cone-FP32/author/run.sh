#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 MKL_NUM_THREADS=2
taskset -c 5,6 python resolve.py > resolve.log 2>&1
taskset -c 5,6 ./cone cone > cone.log 2>&1
sha256sum C.bin resolve.bin > FROZEN.sha256
taskset -c 5,6 ./cone residual > residual.log 2>&1
taskset -c 5,6 ./cone blocks > blocks.log 2>&1
