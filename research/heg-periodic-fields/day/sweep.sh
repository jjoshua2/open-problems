#!/bin/bash
# Independent new chains at three densities. The training banks at 32 are shared.
set -euo pipefail
source day/env.sh
case "$1" in
  solids)
    research_cpu day/rsfit.py solve c64S nextS
    research_cpu day/rsfit.py solve c64P nextP
    research_cpu day/rsfit.py solve c128S testS10 testS11
    research_cpu day/rsfit.py solve c128P testP10 testP11
    for r in 30 33 31; do
      seed=$((733000+(r-30)*1000))
      measure "c64S${r}t10" "$seed" 64 --fit "c64S$r" --rs "$r" --burn 1000 --count 1664
      for j in 0 1; do
        measure "c64P${r}t1$j" $((seed+100+j*100)) 64 --tw "$j" --fit "c64P$r" --rs "$r" --spin polar --burn 1000 --count 1664
        measure "c128P${r}t1$j" $((seed+300+j*100)) 128 --tw "$j" --fit "c128P$r" --rs "$r" --spin polar --burn 1100 --count 1792
        measure "c128S${r}t1$j" $((seed+500+j*100)) 128 --tw "$j" --fit "c128S$r" --rs "$r" --burn 1100 --count 1664
      done
      research_cpu day/locked.py "c64P${r}t11" "c128P${r}t10" "c128P${r}t11"
      research_cpu day/rsfit.py test "c64S${r}t10" "c64P${r}t10" "c128P${r}t10" "c128P${r}t11" "c128S${r}t10" "c128S${r}t11"
    done
    ;;
  fluids)
    for spin in P S H; do
      research_cpu day/rsfit.py solve "g64$spin" "gas${spin}B64"
      research_cpu day/rsfit.py solve "g128$spin" "gas${spin}B10" "gas${spin}B11"
    done
    for r in 30 33 31; do
      seed=$((738000+(r-30)*1000))
      for spin in P S H; do
        gas_measure "g64${spin}${r}t10" "$seed" 64 "gas$spin" --fit "g64$spin$r" --rs "$r" --burn 1250 --count 1536
        for j in 0 1; do
          gas_measure "g128${spin}${r}t1$j" $((seed+100+j*100)) 128 "gas$spin" --tw "$j" --fit "g128$spin$r" --rs "$r" --burn 1400 --count 1536
        done
        research_cpu day/rsfit.py test "g64${spin}${r}t10" "g128${spin}${r}t10" "g128${spin}${r}t11"
        seed=$((seed+300))
      done
    done
    ;;
  *) echo 'Use solids or fluids'; exit 2 ;;
esac
