#!/bin/bash
# queue.sh : waits until no op_verify score runs anywhere on the box, then scores the packaged theory states rs 0.5, 1, 2 with v1.14.3 seed 1, strictly one at a time.
V=/workspace/x_sc54_dense/repo/research/x-sc54-dense-records/theory/verify
for rs in 0.5 1 2; do
  [ -s $V/score_${rs}_seed1.json ] && continue
  while pgrep -f "op_verify.py score" > /dev/null; do sleep 20; done
  sleep 5
  while pgrep -f "op_verify.py score" > /dev/null; do sleep 20; done
  echo "$(date +%T) starting score rs $rs" >> $V/queue.log
  bash $V/score.sh $rs >> $V/queue.log 2>&1
done
echo "$(date +%T) queue done" >> $V/queue.log
