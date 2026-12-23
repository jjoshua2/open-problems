#!/bin/bash
set -euo pipefail
source day/env.sh
research_cpu day/gasbuild.py
research_cpu day/gascheck.py
# Preserve failed pilot gasP64. Valid production jobs use new seeds and names.
if [[ ! -s work/day/gasP64.npz ]]; then
  research_cpu day/gas.py gasP64 730000 64 gasP --burn 1200 --count 1344 --legacy || research_cpu -c 'from plane import data;assert not data("gasP64")["valid"]'
fi
seed=745000
for spin in P S H; do
  k=gas$spin
  gas_measure "${k}A64" "$seed" 64 "$k" --burn 1200 --count 1344
  research_cpu day/joint2.py train "${k}A64" "${k}Fit64" 2 .08 .74 .24 1
  gas_measure "${k}B64" $((seed+100)) 64 "$k" --fit "${k}Fit64" --burn 1400 --count 1792
  for j in 0 1; do
    gas_measure "${k}1$j" $((seed+200+100*j)) 128 "$k" --tw "$j" --burn 1250 --count 1152
    research_cpu day/joint2.py train "${k}1$j" "${k}Fit1$j" 2 .11 .72 .24 1
  done
  research_cpu day/twins.py "${k}Fit" "${k}Fit128"
  for j in 0 1; do
    gas_measure "${k}B1$j" $((seed+400+100*j)) 128 "$k" --tw "$j" --fit "${k}Fit128" --burn 1400 --count 1664
  done
  research_cpu day/gascheck.py "${k}B64" "${k}B10" "${k}B11"
  seed=$((seed+600))
done
