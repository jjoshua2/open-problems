#!/bin/bash
# the periodic 16x16 pair; run again after a stop: it goes on from its save
cd /home/claude/w/pairs; export JAX_PLATFORMS=cpu OMP_NUM_THREADS=4 OMP_WAIT_POLICY=passive
exec /home/claude/w/vq/bin/python -u /home/claude/pairindex/verify.py pair --instance-file /home/claude/w/qmbl/data/TFIsing/square_256_P_3.05.json --state c:/home/claude/w/pairs/st/dstate.so --params st/P16.dst --configs ../fscore/square_256_P_3.05_cfg.npz --max-hours 30 --seeds 26123016 73061016 --dir pP16 >> P16.log 2>&1
