#!/bin/bash
# Which conditioned terms matter? Same start (onsite state), same 6x16 budget, one or all of the new blocks frozen at zero. usage: ablate.sh steps
for v in field:fm,hop,kap field_mix:hop,kap field_hop:fm,kap field_kernel:fm,hop all:none; do n=${v%%:*}; f=${v#*:}; [ $f = none ] && f=
  python3 ttrain.py --kind cbf --init runs/a16_onsite.npz --out runs/ab_$n --freeze "$f" --steps $1 --lr 0.2 --per 16 --thin 1 --burn 20 --minutes 60 > runs/ab_$n.out 2>&1
done
