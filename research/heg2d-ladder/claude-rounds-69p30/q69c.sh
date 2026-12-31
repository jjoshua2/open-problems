#!/bin/bash
# 69 electrons rs 30, rounds liquid from 57 electrons: q69c.sh UNTIL
cd /home/claude/cr57/train; export JAX_PLATFORMS=cpu JAX_ENABLE_X64=true OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=4 VERIFIER=/home/claude/ver291 VERIFIER_PYTHON=/home/claude/vver/bin/python
W=/home/claude/rl/w69p30
/home/claude/vver/bin/python -u cell.py /home/claude/rl/src/t57_30.npz /home/claude/qmbl/data/HEG2D/square_69_P_69_0_30.json $W --liquid --iters 40 --nw 2048 --settle 0.5 --own 65536 --seeds 77501,77502 --until ${1:-own} >> /home/claude/rl/r69p30.log 2>&1
cp -r $W /home/claude/rl/r69p30.log /home/claude/rl/q69c.sh /mnt/project-files/heg2d-ib/rounds69p30/
