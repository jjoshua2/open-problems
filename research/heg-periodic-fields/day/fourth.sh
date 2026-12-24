#!/bin/bash
# Fourth gas update. Fit on the first local test, reserve echo for comparison.
set -euo pipefail
source day/env.sh
for j in 0 1; do
    research_cpu day/joint2.py train "newGas128t1$j" "last128t1$j" 3 .20 .48 .16 1 1
done
research_cpu day/twins.py last128t last128
for j in 0 1; do
    gas_measure "fourGas128t1$j" $((759000+100*j)) 128 gasP --rs 30 --tw "$j" --fit last128 --burn 1900 --count 3584 --step .090 --leaps 8 --jitter .19
done
research_cpu day/gascheck.py fourGas128t10 fourGas128t11
research_cpu day/locked.py fourGas128t10 fourGas128t11
research_cpu day/orders.py fourGas128t10 fourGas128t11
# The five very slow chains invalidate the whole pair of banks.
# Keep raw diagnostics. Exclude fourth-fit rows from the comparison table.
research_cpu day/frontier.py new64 new128 echo64 echo128
