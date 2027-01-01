#!/usr/bin/env bash
# SPDX-License-Identifier: Apache-2.0
# Committed export only, with output directories absent. No private banks needed.
set -euo pipefail
j=${1:?batch}
[[ $j =~ ^[1-4]$ ]]
: "${INDEX:?dedicated index}"
sh "$INDEX/start.sh"
python3 -B "$INDEX/verify.py" --pins
source flex24/env.sh
export PYTHONPATH=map64:shape33:response33:matched33:dilation33:range12:$PYTHONPATH PYTHONDONTWRITEBYTECODE=1
dest=map64/batch$j
mkdir -p work/map64
mkdir "$dest" "work/map64/batch$j"
bash dilation33/run.sh build
bash response33/run.sh build
cp work/dilation33/build.sha256 "$dest/"
sha256sum map64/{sample64,screen64,mapstate,targetfit}.py map64/{launch.sh,plan.md,fitG.json,fitC.json,screen64.json} shape33/shape?.json work/guide31/values.so > "$dest/inputs.sha256"
for stage in test sample; do
    sha256sum --quiet -c "$dest/build.sha256"
    sha256sum --quiet -c "$dest/inputs.sha256"
    run_heg map64/sample64.py "$j" "$stage"
    sha256sum "$dest"/*.json > "$dest/$stage.sha256"
done
sha256sum --quiet -c "$dest/test.sha256"
sha256sum --quiet -c "$dest/sample.sha256"
