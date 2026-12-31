#!/bin/bash
# continue rs 50 from iteration 14 for a fixed 20 iterations, then one settled test and one crowded-start test. Written before any of its results.
mkdir -p /home/claude/tr2/runs /home/claude/tr2/last /home/claude/tr2/q/logs /home/claude/tr2/q/states/fcc_226_P_113_113_50; cd /home/claude/tr2; P=/home/claude/vver/bin/python; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=4 OMP_WAIT_POLICY=passive JAX_PLATFORMS=cpu
[ -f seed ] || python3 -c 'import secrets;print(secrets.randbelow(2**31))' > seed
$P ../tr/train_sw.py ../tr/t50.it14.npz t50b.npz --iters 20 --nw 256 --moves 10 --plain 5 --burn 5 --fix H0,V0,W0,e0,E0,B0,C0,A0,L0,H1,V1,W1,e1,E1,B1,C1,A1,L1 --clip 0.4 --share 0.4 --memory 0.85 --settle 0.6 --quiet 1 --stat ../tr/t50.npz.stat.npz --seed $(cat seed) > t50b.log 2>&1
$P -c "
import numpy as np;z=np.load('t50b.npz');np.savez('q/states/fcc_226_P_113_113_50/params.npz',**{k[2:]:z[k] for k in z.files if k[:2]=='p_'})"
RQ=$PWD/q LASTPOS=$PWD/last $P ../rr/screen.py fcc_226_P_113_113_50 >> scr50b.log 2>&1
OMP_NUM_THREADS=4 $P ../rold/qmbl-gas-rounds-spin/train/starts.py t50b.npz 72 5120 > crowd50b.log 2>&1
