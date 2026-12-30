#!/bin/bash
# pair.sh STATE SEED1 SEED2 DIR [INSTANCE]: both full runs on the research verifier with tj.cpp. The same line continues a stopped pair.
cd /home/claude/work/tj; . ../venv2/bin/activate; export VERIFIER=${VERIFIER:-/home/claude/verifier-2.10.0} J=0.35 ENG=$PWD/$1.npz OMP_NUM_THREADS=4
exec python -u accel/pair.py --instance-file data/tJ/${5:-rectangular-6x16_96_PO_h8_J0.35}.json --state tj_mps.py:build_model --params $1.msgpack --kernel tj_mps.py:make_kernel --max-hours ${HOURS:-12} --seeds $2 $3 ${CONFIGS:+--configs $CONFIGS} --dir $4
