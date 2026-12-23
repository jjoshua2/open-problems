#!/bin/bash
# 64 second update. 128 third update, sharing the two twists. Equal training
# counts across spins within a cell, then test against fresh samples.
set -euo pipefail
source day/env.sh
research_cpu day/joint2.py train refit64 nextS64 2 .11 .72 .24 1
research_cpu day/joint2.py train refitP64 nextP64 2 .11 .72 .24 1
research_cpu day/joint2.py score confirm64 nextS64Amp
research_cpu day/joint2.py score refitP6411 nextP64Amp
measure nextS 727000 64 --fit nextS64 --burn 1100 --count 2112
measure nextP 727100 64 --fit nextP64 --spin polar --burn 1100 --count 2112
measure nextP11 727200 64 --tw 1 --fit nextP64 --spin polar --burn 1100 --count 2112
research_cpu day/locked.py nextP11
research_cpu day/compare2.py confirm64 nextS 727300 1152
research_cpu day/compare2.py refitP64 nextP 727310 1152
for t in 10 11; do
  research_cpu day/joint2.py train twinP$t thirdP$t 4 .16 .58 .20 1
  research_cpu day/joint2.py train twinS$t thirdS$t 3 .16 .58 .20 1
done
for k in P S; do
  research_cpu day/twins.py third$k third$k
  research_cpu day/twins.py third$k third$k Amp
done
