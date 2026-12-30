#!/bin/bash
# a screen of #286 with the changed second sampler: short warm-up (512 sweeps, log psi settles within a few hundred), full samples
cd /home/claude/w/pairs; export JAX_PLATFORMS=cpu OMP_NUM_THREADS=4 OMP_WAIT_POLICY=passive
exec /home/claude/w/vq/bin/python -u /home/claude/verifier/op_verify.py score --second --spin-burn 512 --instance-file /home/claude/w/qmbl/data/TFIsing/square_256_P_3.05.json --state c:/home/claude/w/pairs/st/dstate.so --params st/P16.dst --max-hours 3 --seed 30126286 --out screen/second.json >> screen/second.log 2>&1
