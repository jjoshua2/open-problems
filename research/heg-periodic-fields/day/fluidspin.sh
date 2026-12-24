#!/bin/bash
set -euo pipefail
source day/env.sh
# Extra 11 source to reach 10 at 64. Fit at 10, held fixed at 11.
gas_measure g64P32t11 748000 64 gasP --tw 1 --fit gasPFit64 --burn 1400 --count 1792
research_cpu day/gascheck.py g64P32t11
research_cpu day/locked.py g64P32t11 gasPB10 gasPB11
for r in 30 31 33; do
  gas_measure "g64P${r}t11" $((748100+100*(r-30))) 64 gasP --tw 1 --fit "g64P$r" --rs "$r" --burn 1250 --count 1536
  research_cpu day/locked.py "g64P${r}t11" "g128P${r}t10" "g128P${r}t11"
done
