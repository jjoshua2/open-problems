#!/bin/bash
set -euo pipefail
source day/env.sh
research_cpu day/orders.py nextS nextP testP10 testP11 testS10 testS11
research_cpu day/orders.py domainQ64 domainL64 domainQ10 domainQ11 domainL10 domainL11
for k in S H P; do
  research_cpu day/orders.py gas${k}B64 gas${k}B10 gas${k}B11
done
for r in 30 31 33; do
  for k in c64S c64P g64S g64P g64H; do
    research_cpu day/orders.py "${k}${r}t10"
  done
  for k in c128S c128P g128S g128P g128H; do
    research_cpu day/orders.py "${k}${r}t10" "${k}${r}t11"
  done
done
research_cpu day/orders.py smooth c64S c128S g64S g128S
