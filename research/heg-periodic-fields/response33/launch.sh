#!/usr/bin/env bash
# SPDX-License-Identifier: Apache-2.0
# Committed export only, with output directories absent. No private banks needed.
set -euo pipefail
j=${1:?batch}
[[ $j == 1 || $j == 2 ]]
: "${INDEX:?dedicated index}"
sh "$INDEX/start.sh"
python3 -B "$INDEX/verify.py" --pins
source flex24/env.sh
export PYTHONPATH=response33:matched33:dilation33:range12:$PYTHONPATH PYTHONDONTWRITEBYTECODE=1
dest=response33/batch$j
mkdir -p work/response33
mkdir "$dest" "work/response33/batch$j"
bash dilation33/run.sh build
bash response33/run.sh build
cp work/dilation33/build.sha256 "$dest/"
sha256sum response33/{live,fit,screen}.py response33/{launch,run}.sh response33/response?.json response33/screen.json work/guide31/values.so > "$dest/inputs.sha256"
for stage in test sample; do
    sha256sum --quiet -c "$dest/build.sha256"
    sha256sum --quiet -c "$dest/inputs.sha256"
    run_heg response33/live.py "$j" "$stage"
    sha256sum "$dest"/*.json > "$dest/$stage.sha256"
done
sha256sum --quiet -c "$dest/test.sha256"
sha256sum --quiet -c "$dest/sample.sha256"
