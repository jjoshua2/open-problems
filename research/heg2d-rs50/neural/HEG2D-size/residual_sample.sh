#!/bin/bash
set -eo pipefail
cd "$(dirname "$0")"
source env.sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=3
for r in 16 50; do
    name=trishort$r
    if [[ "${1:-}" == --sample ]]; then
        seed=$(python -c "import json;print(json.load(open('residual/endpoints.json'))['$name']['seed'])")
        python cell26.py 1 "$r" "$seed" "$name"
    fi
    python cell_eval.py "$name"
    python cell_bank.py "$name" 4 8
    python cell_check.py "$name"
    python cell_score.py "$name"
done
