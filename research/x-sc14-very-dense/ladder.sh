#!/bin/bash
# ladder.sh rs prev [tag] : warm start from the previous (higher) rs state, phase b terms only, 8 rounds
cd /workspace/x_sc14_very_dense/repo/research/x-sc14-very-dense
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
echo 1000 > /proc/self/oom_score_adj
rs=$1; prev=$2; tag=${3:-w}
PY=/workspace/hubbard/venv/bin/python
if [ ! -f ckpt/r14_${rs}_${tag}.done ]; then
  if [ -f ckpt/r14_${rs}_${tag}.npz ]; then M=MORE=1; src=ckpt/r14_${rs}_${tag}.npz; else M=""; src=$prev; fi
  env $M nice -n 19 $PY refit.py $src ckpt/r14_${rs}_${tag}.npz 14 $rs 8 0.05 "u h p ps fg fv ft fs f0 orb flow" 256 64 >> ckpt/r14_${rs}_${tag}.log 2>&1
  n=$(python3 -c "import numpy as np; print(int(np.load('ckpt/r14_${rs}_${tag}.npz')['rounds']))"); [ "$n" -ge 8 ] && touch ckpt/r14_${rs}_${tag}.done
fi
echo LADDER $rs $tag $(date)
