#!/bin/bash
# Frozen trials. Run after day/replay.sh build for 2D. No fitting or earlier banks.
set -euo pipefail
source day/env.sh
case "$1" in
  3d)
    export OMP_NUM_THREADS=1
    research_cpu day/chain3.py externalA 810000 2400 2048 12
    research_cpu day/chain3.py externalB 811000 2400 2048 12
    research_cpu day/report3.py externalA externalB
    ;;
  32)
    research_cpu day/scalar.py
    for j in 0 1; do
        measure "outsideP1$j" $((812000+100*j)) 128 --tw "$j" --spin polar --fit thirdP --burn 1500 --count 3456
        measure "outsideS1$j" $((812200+100*j)) 128 --tw "$j" --fit thirdS --burn 1500 --count 2496
    done
    research_cpu day/validation.py outsideP10 outsideP11 outsideS10 outsideS11
    research_cpu day/locked.py outsideP10 outsideP11
    research_cpu -c 'from wide import run
for j,k in enumerate(("outsideP10","outsideP11","outsideS10","outsideS11")): run(k, 816000+100*j)'
    ;;
  cap)
    research_cpu day/ceiling.py
    for j in 0 1; do
        gas_measure "outsideCap1$j" $((817000+100*j)) 128 gasP --rs 30 --tw "$j" --fit cap128 --burn 2000 --count 4096 --step .085 --leaps 7 --jitter .15
        research_cpu day/gascheck.py "outsideCap1$j"
    done
    research_cpu day/orders.py outsideCap10 outsideCap11
    research_cpu day/locked.py outsideCap10 outsideCap11
    ;;
  30)
    research_cpu day/scalar.py
    research_cpu day/gasbuild.py
    bash day/test30.sh 64 813000 5120 outside
    bash day/test30.sh 128 814000 3072 outside
    for j in 0 1; do
        gas_measure "lastOutside1$j" $((815000+100*j)) 128 gasP --rs 30 --tw "$j" --fit last128 --burn 1900 --count 3584 --step .090 --leaps 8 --jitter .19
    done
    research_cpu day/gascheck.py lastOutside10 lastOutside11
    research_cpu day/locked.py lastOutside10 lastOutside11
    ;;
  *) echo 'Use 3d, 32, cap or 30'; exit 2 ;;
esac
