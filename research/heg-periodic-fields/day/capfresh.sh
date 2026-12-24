#!/bin/bash
# Fresh independent starts, same fixed gate. No snapshots inherited from the failed jobs.
set -euo pipefail
source day/env.sh
for j in 0 1; do
    gas_measure "freshCap1$j" $((763000+100*j)) 128 gasP --tw "$j" --rs 30 --fit cap128 --step .091 --leaps 6 --burn 1350 --count 1792
    research_cpu day/gascheck.py "freshCap1$j"
done
research_cpu day/orders.py freshCap10 freshCap11
research_cpu day/locked.py freshCap10 freshCap11
