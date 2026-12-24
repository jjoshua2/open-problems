#!/bin/bash
# Test the period-four sublattice pattern with the same third fit as the stripe.
set -euo pipefail
source day/env.sh
research_cpu -c 'from domains import prepare
for j in (0, 1): prepare("thirdQ", "thirdS", "quarter", 128, j)'
for j in 0 1; do
    measure "domainR1$j" $((753000+100*j)) 128 --tw "$j" --fit thirdQ --burn 1240 --count 1792 --step .111 --leaps 6 --jitter .16
    research_cpu -c 'from cosets import test
import sys
test(sys.argv[1], int(sys.argv[2]), kinetic=True)' "domainR1$j" $((753200+100*j))
    research_cpu day/orders.py "domainR1$j"
done
research_cpu day/axisdrop.py domainR10 domainR11
