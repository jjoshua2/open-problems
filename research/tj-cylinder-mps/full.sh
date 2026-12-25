#!/bin/bash
# full.sh STATE SEED1 SEED2: both full-budget runs, then combine. Finished runs are skipped, so the same line resumes at the next run.
cd /home/claude/work/tj; . ../venv/bin/activate; S=$1; I=${INST:-data/tJ/rectangular-6x16_96_PO_h8_J0.35.json}; DUR=${DUR:-/mnt/project-files/hubbard-strips/tj616b}; export OMP_NUM_THREADS=4 J=${J:-0.35} ENG=$S.npz; P=${P:-sc}
for s in $2 $3; do [ -s ${P}_$s.json ] || python -u score_tj.py /home/claude/verifier score --instance-file $I --state tj_mps.py:build_model --params $S.msgpack --kernel tj_mps.py:make_kernel --seed $s --progress ${P}_$s.prog --out ${P}_$s.json > ${P}_$s.log 2>&1; cp ${P}_$s.json ${P}_$s.log $DUR/; done
python /home/claude/verifier/op_verify.py combine --instance-file $I ${P}_$2.json ${P}_$3.json --out ${COMB:-combined.json} > ${P}_combined.log 2>&1; cp ${COMB:-combined.json} ${P}_combined.log $DUR/
