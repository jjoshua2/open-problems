#!/bin/bash
set -euo pipefail
source grid/env.sh
for phase in G C; do
    research_cpu grid/optimize.py "grid${phase}64r30A" "grid${phase}64r30B"
done
