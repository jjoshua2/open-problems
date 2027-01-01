#!/usr/bin/env bash
# SPDX-License-Identifier: Apache-2.0
# A new export only. First argument is the previous completed C11 bank.
set -euo pipefail
: "${INDEX:?dedicated index}"
sh "$INDEX/start.sh"
python3 -B "$INDEX/verify.py" --pins
source flex24/env.sh
export PYTHONPATH=shape33:response33:matched33:dilation33:range12:$PYTHONPATH PYTHONDONTWRITEBYTECODE=1
sha256sum --quiet -c shape33/stopped.sha256
mkdir -p work/shape33
mkdir shape33/batch2 work/shape33/batch2
cp shape33/stopped/* shape33/batch2/
cp "$1" work/shape33/batch2/C11.npz
bash dilation33/run.sh build
bash response33/run.sh build
for stage in build inputs test; do
    sha256sum --quiet -c "shape33/batch2/$stage.sha256"
done
run_heg shape33/resume_shape.py
sha256sum shape33/batch2/?1?*.json > shape33/batch2/sample.sha256
sha256sum --quiet -c shape33/batch2/sample.sha256
sha256sum --quiet -c shape33/batch2/test.sha256
