#!/bin/bash
# Replication of a large standardized kinetic difference in the 64 fluid.
set -euo pipefail
source day/env.sh
for j in 0 1; do
    gas_measure lateG64b$j $((751000+100*j)) 64 gasS --rs 30 --fit g64S30 --step .089 --jitter .2 --leaps 8 --burn 1700 --count 3072
done
research_cpu day/gascheck.py g64S30t10 lateG64b0 lateG64b1
research_cpu day/gasrepeat.py
