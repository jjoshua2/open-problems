#!/bin/bash
# 57 electrons rs 30, rounds liquid from rs 20: q57.sh UNTIL
cd /home/claude/cr57/train; export JAX_PLATFORMS=cpu JAX_ENABLE_X64=true OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=4 VERIFIER=/home/claude/ver291 VERIFIER_PYTHON=/home/claude/vver/bin/python
W=/home/claude/rl/w57p30
/home/claude/vver/bin/python -u cell.py /home/claude/rl/src/t57_20.npz /home/claude/qmbl/data/HEG2D/square_57_P_57_0_30.json $W --liquid --iters 40 --nw 2048 --settle 0.5 --own 65536 --seeds 77301,77302 --until ${1:-own} >> /home/claude/rl/r57p30.log 2>&1
cp -r $W /home/claude/rl/r57p30.log /home/claude/rl/q57.sh /mnt/project-files/heg2d-ib/rounds57p30/
