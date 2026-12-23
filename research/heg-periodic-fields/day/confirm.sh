#!/bin/bash
# Independent repeat of both 128 third-update trials, and the archived P control.
set -euo pipefail
source day/env.sh
for j in 0 1; do
    measure historyP1$j $((742000+100*j)) 128 --spin polar --tw "$j" --burn 1250 --count 1920
    measure verifyP1$j $((742200+100*j)) 128 --spin polar --tw "$j" --fit thirdP --burn 1500 --count 3456
    measure verifyS1$j $((742400+100*j)) 128 --tw "$j" --fit thirdS --burn 1500 --count 2496
    research_cpu day/compare2.py historyP1$j verifyP1$j $((742600+10*j)) 1664
done
research_cpu day/locked.py verifyP10 verifyP11
research_cpu day/contest.py
research_cpu day/remove.py verifyP10 verifyP11 verifyS10 verifyS11
