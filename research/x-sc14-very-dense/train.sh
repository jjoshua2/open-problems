#!/bin/bash
# train.sh rs start [tag] : phase a (pairs, backflow, charge shells, 14 rounds) then phase b (all terms, 8 rounds); checkpointed every round
cd /workspace/x_sc14_very_dense/repo/research/x-sc14-very-dense
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1" JAX_PLATFORMS=cpu
echo 1000 > /proc/self/oom_score_adj
rs=$1; st=$2; tag=${3:-p}
PY=/workspace/hubbard/venv/bin/python
ALL="u h p ps fg fv ft fs f0 orb flow"
if [ ! -f ckpt/r14_${rs}_${tag}a.done ]; then
  M=""; [ -f ckpt/r14_${rs}_${tag}a.npz ] && M=MORE=1
  env $M nice -n 19 $PY refit.py $st ckpt/r14_${rs}_${tag}a.npz 14 $rs 14 0.05 "u h p" 256 64 >> ckpt/r14_${rs}_${tag}a.log 2>&1
  n=$(python3 -c "import numpy as np; print(int(np.load('ckpt/r14_${rs}_${tag}a.npz')['rounds']))"); [ "$n" -ge 14 ] && touch ckpt/r14_${rs}_${tag}a.done
fi
if [ ! -f ckpt/r14_${rs}_${tag}b.done ]; then
  if [ -f ckpt/r14_${rs}_${tag}b.npz ]; then M=MORE=1; src=ckpt/r14_${rs}_${tag}b.npz; else M=""; src=ckpt/r14_${rs}_${tag}a.npz; fi
  env $M nice -n 19 $PY refit.py $src ckpt/r14_${rs}_${tag}b.npz 14 $rs 8 0.05 "$ALL" 256 64 >> ckpt/r14_${rs}_${tag}b.log 2>&1
  n=$(python3 -c "import numpy as np; print(int(np.load('ckpt/r14_${rs}_${tag}b.npz')['rounds']))"); [ "$n" -ge 8 ] && touch ckpt/r14_${rs}_${tag}b.done
fi
echo TRAINED $rs $tag $(date)
