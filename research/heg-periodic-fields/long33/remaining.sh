#!/bin/bash
# SPDX-License-Identifier: Apache-2.0
# Fresh export, j=1 requires the preserved first export. j=2 starts clean.
set -euo pipefail
j=${1:?batch}
[[ $j == 1 || $j == 2 ]]
sh "${INDEX:?set INDEX}/start.sh"
python3 -B "$INDEX/verify.py" --pins
source flex24/env.sh
export PYTHONPATH=matched33:dilation33:range12:$PYTHONPATH PYTHONDONTWRITEBYTECODE=1
dest=long33/batch$j
mkdir -p work/long33
mkdir "$dest" work/long33/batch"$j"
bash dilation33/run.sh build
if [[ $j == 1 ]]; then
    previous=${2:?original first export}
    OLDMANIFEST=$PWD/long33/preserved.sha256
    (cd "$previous" && sha256sum --quiet -c "$OLDMANIFEST")
    cp "$previous"/long33/batch1/{*.json,build.sha256,inputs.sha256,test.sha256} "$dest/"
    cp "$previous"/work/long33/batch1/directC11.npz work/long33/batch1/
    sha256sum --quiet -c "$OLDMANIFEST"
else
    cp work/dilation33/build.sha256 "$dest/"
    sha256sum long33/longer.py long33/launch.sh dilation33/data/fit*.json > "$dest/inputs.sha256"
    run_heg long33/longer.py "$j" test
    sha256sum "$dest"/*.json > "$dest/test.sha256"
fi
sha256sum --quiet -c "$dest/build.sha256"
sha256sum --quiet -c "$dest/inputs.sha256"
sha256sum --quiet -c "$dest/test.sha256"
run_heg long33/remaining.py "$j"
sha256sum --quiet -c "$dest/test.sha256"
sha256sum "$dest"/*.json > "$dest/sample.sha256"
