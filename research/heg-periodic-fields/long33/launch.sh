#!/usr/bin/env bash
# SPDX-License-Identifier: Apache-2.0
# From a disposable committed export, after checking for overlap and reserving the work.
set -euo pipefail
j=${1:?batch}
[[ $j == 1 || $j == 2 ]]
: "${INDEX:?set INDEX}"
sh "$INDEX/start.sh"
python3 -B "$INDEX/verify.py" --pins
source flex24/env.sh
export PYTHONPATH=matched33:dilation33:range12:$PYTHONPATH PYTHONDONTWRITEBYTECODE=1
dest=long33/batch$j
mkdir -p work/long33
mkdir "$dest" work/long33/batch"$j"
bash dilation33/run.sh build
cp work/dilation33/build.sha256 "$dest/"
sha256sum long33/longer.py long33/launch.sh dilation33/data/fit*.json > "$dest/inputs.sha256"
for stage in test sample; do
    sha256sum --quiet -c "$dest/build.sha256"
    sha256sum --quiet -c "$dest/inputs.sha256"
    run_heg long33/longer.py "$j" "$stage"
    sha256sum "$dest"/*.json > "$dest/$stage.sha256"
done
sha256sum --quiet -c "$dest/test.sha256"
sha256sum --quiet -c "$dest/sample.sha256"
