#!/bin/bash
# Compare narrow, fixed-period and longest commensurate collinear patterns.
set -euo pipefail
source day/env.sh
research_cpu day/domains.py singlet64 wall64 64
research_cpu day/domains.py twinS wall128 128
measure domainQ64 726000 64 --fit wall64Q --burn 900 --count 1792
measure domainL64 726100 64 --fit wall64L --burn 900 --count 1792
for j in 0 1; do
    measure domainQ1$j $((726200+100*j)) 128 --tw "$j" --fit wall128Q --burn 950 --count 1536
    measure domainL1$j $((726400+100*j)) 128 --tw "$j" --fit wall128L --burn 950 --count 1536
done
