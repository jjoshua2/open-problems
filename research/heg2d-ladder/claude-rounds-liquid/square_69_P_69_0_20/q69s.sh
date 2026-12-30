#!/bin/bash
# accelerated pairs of the cells that pass the gate, after the screens
while pgrep -f "bash q69.sh" >/dev/null; do sleep 5; done
cd /home/claude/cr57/train; export JAX_PLATFORMS=cpu JAX_ENABLE_X64=true OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=4 VERIFIER=/home/claude/ver291 VERIFIER_PYTHON=/home/claude/vver/bin/python
for j in "10 -84802.27 0.43" "20 -46301.06 0.24"; do set -- $j; W=/home/claude/rl/w69p$1
python3 -c "
import json,sys;o=json.load(open('$W/own.json'));z=(o['energy']-($2))/(o['error']**2+$3**2)**.5;print('rs $1',o['energy'],o['error'],'against $2, standard errors',z);sys.exit(z>-3)" >> /home/claude/rl/gate.log || continue
nice -n 5 /home/claude/vver/bin/python -u cell.py /home/claude/rl/src/t57_$1.npz /home/claude/qmbl/data/HEG2D/square_69_P_69_0_$1.json $W --liquid --iters 40 --nw 2048 --settle 0.5 --own 65536 --seeds 77$11,77$1""2 --until score >> /home/claude/rl/r69p$1.log 2>&1
cp /home/claude/rl/r69p$1.log $W/*.json $W/*.log /mnt/project-files/heg2d-ib/rounds69/w69p$1/ 2>/dev/null; done
