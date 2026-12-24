#!/bin/bash
# sequential VMC: one sc_66 process at a time, round-robin over runs. usage: seq_vmc.sh deadline_epoch target_blocks rs:tag:start ...
echo 1000 > /proc/self/oom_score_adj
cd /workspace/n08_sc66_cusp/wt/research/n08-sc66-cusp-backflow
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1"
DL=$1; TGT=$2; shift 2
while [ $(date +%s) -lt $DL ]; do
  prog=0
  for spec in "$@"; do
    IFS=: read rs tag start <<< "$spec"
    pf=params/rs${rs}_${tag}.npz
    d=runs/rs${rs}_${tag}_${start}
    b=$(ls $d/block*.npz 2>/dev/null | wc -l)
    [ $b -ge $TGT ] && continue
    [ $(date +%s) -ge $DL ] && break
    nice -n 19 /workspace/hubbard/venv/bin/python -u vmc.py $rs $tag $pf $start 1 32 4 $(( b + ${CHUNK:-4} < TGT ? b + ${CHUNK:-4} : TGT )) >> logs/vmc_${rs}_${tag}_${start}.log 2>&1
    prog=1
  done
  [ $prog -eq 0 ] && break
done
echo SEQ_DONE $(date +%T)
