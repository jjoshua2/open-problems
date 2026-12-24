#!/bin/bash
# Retune the most competitive fluid at 30, including independent knot values at 128.
set -euo pipefail
source day/env.sh
research_cpu day/joint2.py train g64P30t10 mesh64 2 .11 .72 .24 1 1
for j in 0 1; do
    research_cpu day/joint2.py train "g128P30t1$j" "mesh128t1$j" 2 .14 .65 .22 1 1
done
research_cpu day/twins.py mesh128t mesh128
for j in 0 1; do
    gas_measure mesh64t1$j $((752000+100*j)) 64 gasP --tw "$j" --rs 30 --fit mesh64 --burn 1550 --count 2560 --step .096 --jitter .2
    gas_measure dense128t1$j $((752200+100*j)) 128 gasP --tw "$j" --rs 30 --fit mesh128 --burn 1600 --count 2304 --step .096 --jitter .2
    research_cpu day/gascheck.py "mesh64t1$j" "dense128t1$j"
done
research_cpu day/locked.py mesh64t11 dense128t10 dense128t11
research_cpu day/orders.py mesh64t10 dense128t10 dense128t11
