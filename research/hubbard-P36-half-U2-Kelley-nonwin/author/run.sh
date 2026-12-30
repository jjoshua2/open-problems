#!/bin/bash
set -euo pipefail
sha256sum -c STRUCTURAL.sha256
./separator init > structural-init.log 2>&1
python -u kelley.py > kelley.log 2>&1
