#!/bin/bash
# second.sh STATE SEED: full-budget run with the verifier's second sampler; energies from its own list of connected configurations
cd /home/claude/work/tj; . ../venv/bin/activate; S=$1; I=data/tJ/rectangular-6x16_96_PO_h8_J0.35.json; DUR=/mnt/project-files/hubbard-strips/tj616b; export OMP_NUM_THREADS=4 J=0.35 ENG=$S.npz; s=$2
[ -s sc_$s.json ] || python -u score_tj.py /home/claude/verifier score --second --instance-file $I --state tj_mps.py:build_model --params $S.msgpack --kernel tj_mps.py:make_kernel --seed $s --progress sc_$s.prog --out sc_$s.json > sc_$s.log 2>&1
cp sc_$s.json sc_$s.log $DUR/
python /home/claude/verifier/op_verify.py combine --instance-file $I sc_601.json sc_$s.json --out combined.json > combined.log 2>&1; cp combined.json combined.log $DUR/
