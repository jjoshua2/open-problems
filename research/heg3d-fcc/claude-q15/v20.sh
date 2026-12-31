#!/bin/bash
# full pairs of 229 electrons, all spins alike, with the research verifier 2.10.0 plus the memory fix of its draft #31 (frozen worktree mem31, 02ff2c1d), one after the other. A pair that was killed starts again in a new folder.
R=/home/claude/vk/pairs; mkdir -p $R; export JAX_PLATFORMS=cpu
while pgrep -f "run_pair.py --instance-file" > /dev/null; do sleep 30; done
s=7000; for d in 80 60 100 40 30; do E=/home/claude/q15/entries/fcc_229_P_229_0_$d; s=$((s+10)); grep -ls '"passed": true' $R/229p_${d}_*/summary.json | grep -q . && continue
n=1; while [ -e $R/229p_${d}_$n ]; do n=$((n+1)); done
cd /home/claude/vk/mem31; /home/claude/vver2/bin/python -u run_pair.py --instance-file $E/instance.json --state jax:$E/state.py:build --params $E/params.npz --chunk-size 4 --max-hours 14 --seeds $((s+1)) $((s+2)) --dir $R/229p_${d}_$n > $R/229p_${d}_$n.out 2>&1; done
