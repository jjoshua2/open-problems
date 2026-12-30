#!/bin/bash
# finish_state.sh CKDIR NAME: export, pack, exact energy, separate check of the amplitudes
cd /home/claude/work/tj; . ../venv/bin/activate; I=data/tJ/rectangular-6x16_96_PO_h8_J0.35.json; H=/mnt/project-files/hubbard-strips/tj616c
export QMBL_DATA=$PWD/data OMP_NUM_THREADS=4
python -u export_tj.py $I $1 tj616c/order.npy $2.npz && python pack_tj.py $2.npz $2.msgpack && python -u exactE.py $I $1 tj616c/order.npy | tee exactE_$2.log
sha256sum $2.msgpack; cp $2.npz $2.msgpack exactE_$2.log $H/
