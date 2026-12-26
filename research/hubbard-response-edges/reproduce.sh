#!/bin/bash
# Full recreation. Run in a clean copy. The two seeds and both cells can be
# expensive. Use analyze.py to replay the archived numbers with NumPy alone.
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS="${OMP_NUM_THREADS:-4}"
python3 fetch.py
bash build.sh
for n in 16 32; do
    python3 sampler.py "$n" 701 24 48 70 3
    python3 shell.py "$n" 701 8
    shifts=1
    if [ "$n" = 16 ]; then shifts=8; fi
    python3 edges.py "$n" 701 "$shifts" 3
    python3 edges.py "$n" 735 "$shifts" 2 20 32 90 3
    python3 edges.py "$n" 791 "$shifts" 2 20 32 110 3
    python3 orbital_step.py "${n}_735" "${n}_791"
done
python3 validate.py
python3 candidate.py
python3 archive.py
python3 analyze.py
python3 cheap.py
python3 exact_edges.py
