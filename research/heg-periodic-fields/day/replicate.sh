#!/bin/bash
# Fixed state, independent chains, step size changed with trajectory length held.
set -euo pipefail
source day/env.sh
research_cpu day/validation.py twinP10 twinP11 twinS10 twinS11
for j in 1 0; do
    measure againP1$j $((729000+100*j)) 128 --tw "$j" --spin polar --step .088 --leaps 7 --burn 1600 --count 3328 --fit twinP
    measure againS1$j $((729200+100*j)) 128 --tw "$j" --step .088 --leaps 7 --burn 1600 --count 2304 --fit twinS
done
research_cpu day/locked.py againP10 againP11
research_cpu day/remove.py againP10 againP11 againS10 againS11
