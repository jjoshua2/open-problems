#!/bin/bash
# wait for seed 11, then run seed 22
while pgrep -f "measure2.py ../runs/ss12_07_second_s1.npz 200 11" >/dev/null; do sleep 3; done
echo 1000 > /proc/self/oom_score_adj
cd /workspace/x_shastry_cpu/wt/research/x-shastry-cpu/weak-magnets
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 nice -n 19 /workspace/hubbard/venv/bin/python measure2.py ../runs/ss12_07_second_s1.npz 200 22 32 > ../runs/meas_ss12_07_seed22.log 2>&1
