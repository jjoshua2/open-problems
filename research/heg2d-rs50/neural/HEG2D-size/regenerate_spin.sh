#!/bin/bash
# Use in a disposable branch checkout. Overwrites generated arrays and summaries.
set -eo pipefail
cd "$(dirname "$0")"
source env.sh
bash compile.sh
python spin_split.py
python -c "from probe_spin import failed,save;save('spin26/raw.json',failed())"
if [[ "$1" == "--sample" ]]; then
    python spin_lock.py setup
    for tag in equal middle high; do python spin_lock.py "$tag"; done
fi
for tag in equal middle high; do
    python spin_run.py bank "$tag"
    python spin_run.py check "$tag"
done
python spin_run.py score
python spin_mix.py
if [[ "$1" == "--sample" ]]; then
    python spin_fifty.py setup
    python spin_fifty.py sample
fi
python spin_fifty.py bank
python spin_fifty.py check
python spin_score50.py
python spin_pressure.py
python spin_modes.py equal middle high control outer polar
python spin_response.py
if [[ "$1" == "--sample" ]]; then
    python spin_dense.py setup
    python spin14_input.py setup
    python spin14_input.py sample
fi
python spin14_input.py bank
python spin14_input.py check
python spin14_input.py modes
python spin_dense.py modes r08 r10 r12 r25a r25b
python spin_score14.py
python spin_path.py
python spin_rank.py
python spin_metric.py
python spin_null.py
python spin_uncertainty.py
