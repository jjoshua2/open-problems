#!/bin/bash
set -euo pipefail
source day/env.sh
research_cpu day/gascheck.py
for k in P S H; do
  research_cpu day/gascheck.py gas${k}B64 gas${k}B10 gas${k}B11
done
research_cpu day/movement.py
