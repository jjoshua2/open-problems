#!/bin/bash
# pair.sh SUM(.npz, .msgpack) SEED1 SEED2 DIR [INSTANCE]: both full runs on the research verifier with the C++ images. The same line continues a stopped pair.
cd /home/claude/work/tj1/symp; . ../../venv2/bin/activate; export VERIFIER=/home/claude/verifier-2.10.0 J=0.3333333333333333 ENG=$PWD/$1.npz OMP_NUM_THREADS=${T:-4}
exec python -u accel/pair.py --instance-file ../data/tJ/${5:-square_64_O_h1_J0.333333}.json --state tj_sym.py:build_model --params $1.msgpack --kernel tj_sym.py:make_kernel --max-hours ${H:-20} --seeds $2 $3 ${CONFIGS:+--configs $CONFIGS} --dir $4
