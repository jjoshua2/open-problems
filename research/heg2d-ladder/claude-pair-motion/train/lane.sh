#!/bin/bash
# lane.sh a|b : two lanes. a: full runs of rs 10, then everything for rs 50. b: starts and full runs of rs 30
cd /home/claude/pm; export VERIFIER=/home/claude/quantum-many-body-leaderboard/verifier KK=10 OPENBLAS_NUM_THREADS=1
hold(){ while pgrep -f "cell.py 114 57 $1 |r/114b$1/train.npz" >/dev/null; do sleep 5; done; }
starts(){ r=$1; hold $r
 [ -f r/114b$r/start.ok ] || { bash prep.sh $r > r/114b$r/prep.log 2>&1 && [ -s r/114b$r/start.npz ] && touch r/114b$r/start.ok; }
 [ -f r/114b$r/start.ok ] || exit
 [ -f r/114b$r/carry.done ] || { echo "carried from 74 electrons at the same density, factor.py" > r/114b$r/carry.log; echo done > r/114b$r/carry.done; }
 [ -f r/114b$r/own.done ] || { echo "skipped: the random starts of pocket.log and the two full runs cover it" > r/114b$r/own.log; echo skipped > r/114b$r/own.done; }
 [ -f r/114b$r/crowd.done ] || bash run.sh 114b$r 114 57 $r none starts --iters 36 --sr 15
 grep -q "still packed" r/114b$r/crowd_long.log 2>/dev/null && touch r/114b$r/crowd_long.done
 [ -f r/114b$r/crowd_long.done ] || { (cd qmbl-heg2d-pair-motion/train; INST=/home/claude/pm/inst114b$r.json /home/claude/vver/bin/python -u crowd.py /home/claude/pm/r/114b$r/train.npz 1800 > /home/claude/pm/r/114b$r/crowd_long.log 2>&1) && touch r/114b$r/crowd_long.done; }
}
full(){ hold $1; [ -f r/114b$1/score2.json ] || bash run.sh 114b$1 114 57 $1 none score --iters 36 --sr 15 --seeds 74$(($1+41)),74$(($1+42)); }
case $1 in a) full 10; starts 50; full 50;; b) starts 30; full 30;; esac
