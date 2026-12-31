#!/bin/bash
# full pair of #286 on verifier pull request 36 (commit 52ddc1e2, worktree /home/claude/pair36); run again after a stop: it goes on from its save
cd /home/claude/w/pairs; export JAX_PLATFORMS=cpu OMP_NUM_THREADS=4 OMP_WAIT_POLICY=passive
exec /home/claude/w/vq/bin/python -u /home/claude/pair36/run_pair.py --instance-file /home/claude/w/qmbl/data/TFIsing/square_256_P_3.05.json --state c:/home/claude/w/pairs/st/dstate.so --params st/P16.dst --configs ../fscore/square_256_P_3.05_cfg.npz --max-hours 30 --seeds 30126361 30126362 --dir pP16-36 >> P16-36.log 2>&1
