#!/bin/bash
# Direct new-chain tests of the full basis, independent of the training streams.
set -euo pipefail
source day/env.sh
measure refit64 722000 64 --fit singlet64 --burn 700 --count 1792
measure refitP64 722100 64 --fit aligned64 --spin polar --burn 700 --count 1792
for j in 0 1; do
    measure refit1$j $((722200+100*j)) 128 --tw $j --fit singlet1$j --burn 700 --count 1536
    measure refitP1$j $((722400+100*j)) 128 --tw $j --fit aligned1$j --spin polar --burn 700 --count 1536
done
measure refitP6411 722600 64 --tw 1 --spin polar --fit aligned64 --burn 700 --count 1536
research_cpu day/locked.py refitP6411 refitP10 refitP11
