#!/bin/bash
set -euo pipefail
source day/env.sh
for j in 0 1; do
  measure twinP1$j $((725000+100*j)) 128 --spin polar --tw "$j" --fit twinP --burn 1100 --count 2816
  measure twinS1$j $((725200+100*j)) 128 --tw "$j" --fit twinS --burn 1100 --count 2112
done
research_cpu day/locked.py twinP10 twinP11
for j in 0 1; do
  research_cpu day/compare2.py refitP1$j twinP1$j $((725400+10*j)) 1280
  research_cpu day/compare2.py refit1$j twinS1$j $((725420+10*j)) 896
done
