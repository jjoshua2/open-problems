#!/bin/bash
# Selected low-rs crossover candidate. Frozen comparison, then matching local steps.
set -euo pipefail
source day/env.sh
for j in 0 1; do
    gas_measure "fixedGas1$j" $((754000+100*j)) 64 gasP --rs 30 --tw "$j" --fit mesh64 --burn 1900 --count 4096 --step .088 --leaps 9
    measure "fixedWC1$j" $((754200+100*j)) 64 --spin polar --rs 30 --tw "$j" --fit c64P30 --burn 1900 --count 4096 --step .107 --leaps 7
done
research_cpu day/locked.py fixedGas10 fixedGas11 fixedWC10 fixedWC11
research_cpu day/gascheck.py fixedGas10 fixedGas11
research_cpu day/validation.py fixedWC10 fixedWC11
