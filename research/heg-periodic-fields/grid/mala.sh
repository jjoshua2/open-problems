#!/bin/bash
set -euo pipefail
source grid/env.sh
for j in 0 1; do
    research_cpu grid/mala.py "$j"
done
