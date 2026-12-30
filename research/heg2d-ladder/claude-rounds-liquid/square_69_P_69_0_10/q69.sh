#!/bin/bash
# 69 electrons, rounds liquid: training, crowded starts and own sampling at rs 10, then rs 20
cd /home/claude/cr57/train; export JAX_PLATFORMS=cpu JAX_ENABLE_X64=true OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=4 VERIFIER=/home/claude/ver291 VERIFIER_PYTHON=/home/claude/vver/bin/python
for r in 10 20; do W=/home/claude/rl/w69p$r; mkdir -p $W
nice -n 5 /home/claude/vver/bin/python -u cell.py /home/claude/rl/src/t57_$r.npz /home/claude/qmbl/data/HEG2D/square_69_P_69_0_$r.json $W --liquid --iters 40 --nw 2048 --settle 0.5 --own 65536 --seeds 77${r}1,77${r}2 --until own >> /home/claude/rl/r69p$r.log 2>&1
mkdir -p /mnt/project-files/heg2d-ib/rounds69; cp -r $W /home/claude/rl/r69p$r.log /mnt/project-files/heg2d-ib/rounds69/; done
