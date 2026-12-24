#!/bin/bash
# guard.sh : runs the sc54 job queue, restarting jobs killed by the box-wide OOM (other agents' bursts), waiting for free memory before each launch.
cd /workspace/x_sc54_dense/repo/research/x-sc54-dense-records
LOG=checks/guard.log
avail() { awk '/MemAvailable/{print int($2/1024)}' /proc/meminfo; }
waitmem() { while [ $(avail) -lt 2500 ]; do sleep 5; done; }
rounds() { /workspace/hubbard/venv/bin/python -c "import numpy as np,sys; print(int(np.load(sys.argv[1])['rounds']))" $1 2>/dev/null || echo 0; }
# training jobs: name, rs, start, out, target rounds, terms
train_until() { # rs start out target terms
  while [ $(rounds $3) -lt $4 ]; do
    waitmem; left=$(( $4 - $(rounds $3) ))
    echo "$(date +%T) train $3 rounds $(rounds $3)/$4 launch $left" >> $LOG
    bash train_slow.sh $1 $2 $3 $left "$5" >> $LOG 2>&1
    sleep 3
  done
  echo "$(date +%T) train $3 done rounds $(rounds $3)" >> $LOG
}
eval_until() { # rs state tag seed draws start
  s=$(echo $6 | tr ':' '_'); out=checks/eval_$3_${s}_$4.json
  while [ ! -s $out ]; do
    waitmem; echo "$(date +%T) eval $out launch" >> $LOG
    bash checks/eval_more.sh $1 $2 $3 $4 $5 $6 >> $LOG 2>&1
    sleep 3
  done
  echo "$(date +%T) eval $out done" >> $LOG
}
case $1 in
  t1) train_until 1 snap/r54_1_a_r5.npz ckpt/r54_1_b.npz 4 "u h p fg fv ft fs" ;;
  td05) train_until 0.5 snap/r54_0.5_c_r4.npz ckpt/r54_0.5_d.npz 4 "u h p ps fg fv ft fs orb flow" ;;
  td2) train_until 2 snap/r54_2_b_r4.npz ckpt/r54_2_c.npz 4 "u h p ps fg fv ft fs orb flow" ;;
  e05) eval_until 0.5 snap/r54_0.5_c_r4.npz c05_r4 101 120 uniform; eval_until 0.5 snap/r54_0.5_c_r4.npz c05_r4 102 60 crowd:0.3; eval_until 0.5 snap/r54_0.5_c_r4.npz c05_r4 103 60 crowd:0.15 ;;
  e2) eval_until 2 snap/r54_2_b_r4.npz b2_r4 101 120 uniform; eval_until 2 snap/r54_2_b_r4.npz b2_r4 102 60 crowd:0.3; eval_until 2 snap/r54_2_b_r4.npz b2_r4 103 60 crowd:0.15 ;;
  e05x) eval_until 0.5 snap/r54_0.5_c_r4.npz c05_r4 111 120 uniform; eval_until 0.5 snap/r54_0.5_c_r4.npz c05_r4 112 120 uniform ;;
esac
