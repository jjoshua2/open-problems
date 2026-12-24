#!/bin/bash
# Keeps this line's checkpointed jobs alive across box-wide OOM group kills (which also kill resume loops).
# Starts a job only if it is not running and not finished, and only if MemAvailable > MINAV_MB.
cd /workspace/spin_pair_repair/code
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1" JAX_PLATFORMS=cpu
P=/workspace/hubbard/venv/bin/python
MINAV_MB=4500
MAXVMC=2
LOG=../logs/supervise_spr.log
names=(rw26 s2_26 vmc5base vmc5Emin vmc50base vmc50S2min)
cmds=(
 "rw.py square_26_P_13_13_50 nconf=512 bank=../banks/square_26_P_13_13_50_small.npz out=../out/rw_square_26_P_13_13_50.npz chunk=32"
 "s2.py square_26_P_13_13_50 512"
 "vmctheta.py square_58_P_29_29_5 which=base B=16 burn=200 keep=24 thin=10 seed=3"
 "vmctheta.py square_58_P_29_29_5 which=Emin B=16 burn=200 keep=24 thin=10 seed=3"
 "vmctheta.py square_58_P_29_29_50 which=base B=16 burn=200 keep=24 thin=10 seed=3"
 "vmctheta.py square_58_P_29_29_50 which=S2min B=16 burn=200 keep=24 thin=10 seed=3"
)
logs=(../logs/rw_square_26_P_13_13_50.log ../logs/s2_26_50.log ../logs/vmc_58_5_base.log ../logs/vmc_58_5_Emin.log ../logs/vmc_58_50_base.log ../logs/vmc_58_50_S2min.log)
donef=("../out/rw_square_26_P_13_13_50.npz" "" "../out/vmc/square_58_P_29_29_5_base.npz" "../out/vmc/square_58_P_29_29_5_Emin.npz" "../out/vmc/square_58_P_29_29_50_base.npz" "../out/vmc/square_58_P_29_29_50_S2min.npz")
echo 1000 > /proc/self/oom_score_adj
while true; do
  all=1
  for i in 0 1 2 3 4 5; do
    c="${cmds[$i]}"; lg="${logs[$i]}"; df="${donef[$i]}"
    if [ -n "$df" ] && [ -f "$df" ]; then
      if [ "${names[$i]}" = rw26 ]; then
        d=$($P -c "import numpy as np; print(int(np.load('$df')['done']))" 2>/dev/null); [ "$d" = 512 ] && continue
      else continue; fi
    fi
    if [ "${names[$i]}" = s2_26 ] && grep -q '<S\^2>' "$lg" 2>/dev/null; then continue; fi
    all=0
    if pgrep -f "$P -u $c" > /dev/null; then continue; fi
    if [[ "$c" == vmctheta* ]] && [ $(pgrep -fc 'python -u vmctheta.py') -ge $MAXVMC ]; then continue; fi
    av=$(awk '/MemAvailable/ {print int($2/1024)}' /proc/meminfo)
    if [ "$av" -lt "$MINAV_MB" ]; then echo "$(date +%T) wait ${names[$i]} avail ${av}MB" >> $LOG; continue; fi
    echo "$(date +%T) start ${names[$i]} avail ${av}MB" >> $LOG
    echo "[supervise $(date +%T)] $c" >> "$lg"
    ( echo 1000 > /proc/self/oom_score_adj; nohup setsid nice -n 19 $P -u $c >> "$lg" 2>&1 & )
    sleep 45
  done
  [ $all = 1 ] && { echo "$(date +%T) all done" >> $LOG; exit 0; }
  sleep 30
done
