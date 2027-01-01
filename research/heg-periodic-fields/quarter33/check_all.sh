#!/usr/bin/env bash
# SPDX-License-Identifier: Apache-2.0
# Archived arithmetic and integrity checks only. No training or new verifier runs.
set -euo pipefail
export CUDA_VISIBLE_DEVICES='' JAX_PLATFORMS=cpu PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 OMP_WAIT_POLICY=PASSIVE OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1
export MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
unset PYTHONPATH
for f in matched33/verify long33/verify response33/check shape33/check pulse33/check map64/check quarter33/check; do
    echo "Checking $f"
    bash "$f.sh"
done
python3 -B quarter33/overview.py
python3 -B quarter33/test_overview.py
