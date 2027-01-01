#!/usr/bin/env bash
# SPDX-License-Identifier: Apache-2.0
set -euo pipefail
export PYTHONPATH=map64:shape33:response33:matched33:dilation33:range12:flex24:motion:guide31:grid:day:follow:release:winding:spinsector:competition:lowq:spinfit:spectra:joint:response:exchange
export PYTHONDONTWRITEBYTECODE=1 CUDA_VISIBLE_DEVICES='' JAX_PLATFORMS=cpu
sha256sum --quiet -c map64/checksums.sha256
python3 -B map64/verify64.py --count 4
python3 -B map64/recovery.py
