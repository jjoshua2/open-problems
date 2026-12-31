#!/usr/bin/env bash
# SPDX-License-Identifier: Apache-2.0
# From research/heg-periodic-fields. Compact checks only. No trajectory reads.
set -euo pipefail
source flex24/env.sh
export PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=dilation33:range12:$PYTHONPATH
for f in dilation33/*.sha256; do sha256sum --quiet -c "$f"; done
bash dilation33/replay.sh check
run_heg dilation33/share33.py reduce
run_heg dilation33/midpoint.py
run_heg dilation33/twist33.py reduce
run_heg dilation33/twist_gap.py
run_heg dilation33/fresh128.py reduce
run_heg dilation33/freshC.py reduce
run_heg dilation33/splitsC.py
run_heg dilation33/figure.py
echo "Compact 33 checks passed"
