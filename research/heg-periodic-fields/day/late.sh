#!/bin/bash
# Independent targeted replication of the second-fit 11 pinned pair flux.
set -euo pipefail
source day/env.sh
for j in 0 1; do
    measure lateP11b$j $((750000+100*j)) 128 --spin polar --tw 1 --fit twinP --step .108 --jitter .2 --leaps 7 --burn 1800 --count 4096
    research_cpu day/diagnose.py lateP11b$j
done
research_cpu day/diagnose.py pool fluxIndependent lateP11b0 lateP11b1
research_cpu day/diagnose.py pool fluxAll twinP11 againP11 langevinP11 auditP11 lateP11b0 lateP11b1
research_cpu day/late.py
