#!/bin/bash
set -euo pipefail
sha256sum -c INPUT.sha256
python -u dual.py > dual.log 2>&1
