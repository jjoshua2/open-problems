#!/bin/bash
set -euo pipefail
source grid/env.sh
for j in 0 1; do
    gas_measure "gridFrozen1$j" $((911000+100*j)) 128 gasP --tw "$j" --fit cap128 --rs 30 --chains 12 --burn 1780 --count 3584 --step .081 --jitter .22 --leaps 8
    research_cpu day/gascheck.py "gridFrozen1$j"
done
