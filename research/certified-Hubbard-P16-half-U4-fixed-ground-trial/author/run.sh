#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 MKL_NUM_THREADS=2
taskset -c 5,6 ./ground first > first.log 2>&1
taskset -c 5,6 python ritz.py > ritz.log 2>&1
taskset -c 5,6 ./ground second > second.log 2>&1
sha256sum q.bin ab.bin ritz.bin > FROZEN.sha256
taskset -c 5,6 ./ground exact > exact.log 2>&1
