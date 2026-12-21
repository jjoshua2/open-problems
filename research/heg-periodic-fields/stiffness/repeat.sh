#!/usr/bin/env bash
set -eu
export OPENBLAS_NUM_THREADS=1
for tag in rep114_37 rep114_34 rep114_40; do
  python stiffness/sweep.py "$tag"
  python stiffness/metrics.py "$tag"
  python stiffness/project.py "$tag"
  python stiffness/rings.py "$tag"
  python stiffness/analyze.py "$tag"
  python stiffness/reduce.py "$tag"
done
