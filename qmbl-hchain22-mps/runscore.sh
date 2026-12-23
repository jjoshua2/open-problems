#!/bin/bash
# One full-budget measurement: runscore.sh R SEED [--second], R = 1, 1.4, 1.8 or 2.8. Needs QMBL_VERIFIER.
# --chunk-size must be at least 58411, the operator's padded row length; below that NetKet expands a whole
# block of 2,048 samples at once and runs out of memory.
export OMP_NUM_THREADS=1; i=chain_22_O_R$1_sto6g
python -u score_burnin.py $QMBL_VERIFIER score --instance-file $QMBL_VERIFIER/instances/Hchain/$i.json --state c:libmps_state.so \
  --params states/$i.bin --seed $2 $3 --chunk-size 262144 --host-chunk 262144 --out scores/score_R$1_seed$2.json
