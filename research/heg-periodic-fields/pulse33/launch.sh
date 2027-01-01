#!/usr/bin/env bash
# SPDX-License-Identifier: Apache-2.0
set -euo pipefail
: "${INDEX:?dedicated index}"
sh "$INDEX/start.sh"
python3 -B "$INDEX/verify.py" --pins
source flex24/env.sh
export PYTHONPATH=work/pulse33/src:pulse33:shape33:response33:matched33:dilation33:range12:$PYTHONPATH
export PYTHONDONTWRITEBYTECODE=1
mkdir -p work/pulse33
mkdir pulse33/fresh work/pulse33/fresh
bash dilation33/run.sh build
bash response33/run.sh build
cp work/dilation33/build.sha256 pulse33/fresh/
run_heg pulse33/prepare_strong.py
sha256sum pulse33/{launch.sh,prepare_strong.py,strong.py,plan.md} shape33/shape?.json work/guide31/values.so work/pulse33/src/*.py > pulse33/fresh/inputs.sha256
for stage in test sample; do
    sha256sum --quiet -c pulse33/fresh/build.sha256
    sha256sum --quiet -c pulse33/fresh/inputs.sha256
    run_heg pulse33/strong.py "$stage"
    sha256sum pulse33/fresh/*.json > "pulse33/fresh/$stage.sha256"
done
sha256sum --quiet -c pulse33/fresh/test.sha256
sha256sum --quiet -c pulse33/fresh/sample.sha256
