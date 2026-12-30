#!/bin/bash
# 37 electrons rs 75, rounds liquid from 21 electrons: q37.sh UNTIL
cd /home/claude/cr57/train; export JAX_PLATFORMS=cpu JAX_ENABLE_X64=true OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=4 VERIFIER=/home/claude/ver291 VERIFIER_PYTHON=/home/claude/vver/bin/python
W=/home/claude/rl/w37p75
/home/claude/vver/bin/python -u cell.py /home/claude/rl/src/t21_75.npz /home/claude/qmbl/data/HEG2D/square_37_P_37_0_75.json $W --liquid --iters 40 --nw 2048 --settle 0.5 --own 65536 --seeds 77401,77402 --until ${1:-own} >> /home/claude/rl/r37p75.log 2>&1
cp -r $W /home/claude/rl/r37p75.log /home/claude/rl/q57.sh /mnt/project-files/heg2d-ib/rounds37p75/
