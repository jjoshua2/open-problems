#!/bin/bash
# Overwrites generated files. Run in a disposable checkout of the full branch.
set -eo pipefail
cd "$(dirname "$0")"
source env.sh
bash compile.sh
mkdir -p .refine-cache
if [[ ${1:-} == --sample ]]; then
    python refine_lock.py 30
    python refine_lock.py 50
    python refine_cap_draw.py
    python refine_pair.py draw
    python refine_tilt_draw.py
fi
python refine_dev.py build train repeat equal middle high control polar
python refine_test.py archive
python refine_test.py build 30 50
python refine_verify.py 30 50 train repeat equal middle high control polar
python refine_neural.py
python refine_search.py
python refine_holdout.py
python refine_long.py
python refine_tilt.py
python refine_pack.py
