#!/bin/bash
# 6x48 cells with a diagonal hop, from states trained on 6x16 at -0.5, -0.25, 0, 0.25 only: tables, pair factors and projector interpolated linearly in t2, then carried to 6x48. usage: tcells.sh chains samples burn t2...
c=$1 n=$2 b=$3; shift 3
for t in $@; do
  read A B w <<< $(python3 -c "
t=$t; k=[(-.5,'T-50'),(-.25,'T-25'),(0.,'U12'),(.25,'T+25')]
i=max(q for q in range(3) if k[q][0]<=t+1e-9); print(k[i][1],k[i+1][1],(t-k[i][0])/.25)")
  [ -f runs/m16_$t.npz ] || python3 rule.py --mix runs/$A.npz runs/$B.npz $w runs/m16_$t.npz 12 $t
  [ -f runs/m48_$t.npz ] || python3 cbf_transfer.py runs/m16_$t.npz runs/m48_$t.npz 48
  python3 tmeasure.py runs/m48_$t.npz $c $n 1 $b 63 >> runs/tcells.txt
done
