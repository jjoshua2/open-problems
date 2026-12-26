#!/bin/bash
# usage: run.sh INSTANCE OUTDIR BONDS ORDER
echo 1000 > /proc/self/oom_score_adj
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NT=1 MEM=${MEM:-0.9} IP=0
exec nice -n 19 /workspace/x_tj_sq26/venv/bin/python hubbard_dmrg.py "$1" "$2" "$3" "$4"
