#!/bin/bash
set -euo pipefail
source day/env.sh
bash day/kinetic.sh
for j in 0 1; do
  measure testP1$j $((728000+100*j)) 128 --spin polar --tw "$j" --fit thirdP --step .104 --leaps 6 --burn 1100 --count 2304
  measure testS1$j $((728200+100*j)) 128 --tw "$j" --fit thirdS --step .104 --leaps 6 --burn 1100 --count 2304
done
research_cpu day/locked.py testP10 testP11
research_cpu day/validation.py testS10 testS11 testP10 testP11
for j in 0 1; do
  research_cpu day/compare2.py twinP1$j testP1$j $((728400+10*j)) 1280
  research_cpu day/compare2.py twinS1$j testS1$j $((728420+10*j)) 768
done
