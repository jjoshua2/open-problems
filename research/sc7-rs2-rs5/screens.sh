#!/bin/bash
# Independent screen seeds for the frozen b3 states; rerunning resumes from checkpoints.
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
printf "2 201\n2 202\n5 501\n5 502\n" | xargs -P 3 -n 2 sh -c './screen sc 7 0 $0 30 30 12 12 6 0,4 states/rs$0_b3.txt 300000 $1 runs/screen_rs$0_s$1'
for rs in 2 5; do /workspace/hubbard/venv/bin/python analyze.py $rs runs/screen_rs${rs}_s*.bin; done > runs/screens.jsonl
echo DONE >> runs/screens.jsonl
