#!/usr/bin/env bash
# SPDX-License-Identifier: Apache-2.0
# Research root only. Allocate a new directory with no running chains.
set -euCo pipefail
: "${INDEX:?Set INDEX to the dedicated research-index checkout}"
export INDEX
root=${1:?absolute path to NEW output directory}
[[ $root == /* ]]
mkdir "$root"
top=$(git rev-parse --show-toplevel)
pin=d7d6ed936295aa8c2ea7490f5b8b73afe3e58127
export HEG_CORES=${HEG_CORES:-16,18,20,26}
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=4 OMP_THREAD_LIMIT=4
export OMP_WAIT_POLICY=PASSIVE CUDA_VISIBLE_DEVICES='' JAX_PLATFORMS=cpu
ulimit -v 4000000
sh "$INDEX/start.sh"
python3 -B "$INDEX/verify.py" --pins
extract_export() {
    mkdir "$1"
    git -C "$top" archive "$pin:research/heg-periodic-fields" | tar -xf - -C "$1"
    echo "$pin" > "$1/source.commit"
}
extract_export "$root/analysis"
cp map64/verify64.py "$root/analysis/map64/"
(
 cd "$root/analysis"
 bash dilation33/run.sh build
 bash response33/run.sh build
)
for j in 1 2 3 4; do
    sh "$INDEX/start.sh" --check
    extract_export "$root/target$j"
    (cd "$root/target$j" && /usr/bin/time -v bash map64/launch.sh "$j") > "$root/target$j.log" 2>&1
    (
      cd "$root/analysis"
      source flex24/env.sh
      export PYTHONPATH=map64:shape33:response33:matched33:dilation33:range12:$PYTHONPATH
      run_heg map64/verify64.py --archive "$root" "$j"
      run_heg map64/cross64.py "$root" "$j"
      run_heg map64/verify64.py --count "$j" --write
    )
done
