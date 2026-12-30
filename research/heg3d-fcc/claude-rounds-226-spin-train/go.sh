#!/bin/bash
# after step 29 of rs 40: screen and crowded starts of t40, then rs 50 with the curvature of rs 40, then the same tests
cd /home/claude/tr; P=/home/claude/vver/bin/python; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=4 OMP_WAIT_POLICY=passive JAX_PLATFORMS=cpu
FIX=H0,V0,W0,e0,E0,B0,C0,A0,L0,H1,V1,W1,e1,E1,B1,C1,A1,L1
scr(){ mkdir -p q/states/fcc_226_P_113_113_$1 q/logs last; $P -c "
import numpy as np;z=np.load('t$1.npz');np.savez('q/states/fcc_226_P_113_113_$1/params.npz',**{k[2:]:z[k] for k in z.files if k[:2]=='p_'})"; RQ=$PWD/q LASTPOS=$PWD/last $P ../rr/screen.py fcc_226_P_113_113_$1 >> scr$1.log 2>&1; }
until grep -q "| 29 E" t40.log; do sleep 2; done; until [ $(stat -c %Y t40.npz.stat.npz) -ge $(($(stat -c %Y t40.log)-3)) ] ; do sleep 1; done; sleep 2; pkill -f "train_sw.py s40.npz"; cp t40.npz t40.it29.npz
scr 40
[ -f seed50 ] || python3 -c 'import secrets;print(secrets.randbelow(2**31))' > seed50; echo "t50 seed $(cat seed50)" >> seeds.txt
$P train_sw.py s50.npz t50.npz --iters ${N50:-18} --nw 256 --moves 10 --plain 5 --burn 20 --fix $FIX --clip 0.4 --share 0.4 --memory 0.85 --settle 0.6 --quiet 1 --stat t40.npz.stat.npz --seed $(cat seed50) > t50.log 2>&1
scr 50
