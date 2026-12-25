#!/bin/bash
# prep.sh RS : start of 114 electrons at rs 10 or 20 from the 74-electron state at the same density
cd /home/claude/pm; PY=/home/claude/vver/bin/python; r=$1
[ -f src/t74_$r.npz ] || $PY src74.py src/p74_$r.npz $r r/74b5m/train.npz src/t74_$r.npz
(cd qmbl-heg2d-pair-motion/train; NDEV=1 LAW=1 $PY carry.py /home/claude/pm/src/t74_$r.npz /home/claude/pm/r/114b$r/carried.npz 114 57 $r)
$PY factor.py r/114b$r/carried.npz src/t74_$r.npz r/114b$r/start.npz
