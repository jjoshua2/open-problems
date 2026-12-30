#!/usr/bin/env bash
# ce.sh PR CK: compare-evaluators (index verifier) on rows of a running measurement
cd /home/claude/q04; P=$1; O=cmp/$P; export QMBL_ISOLATE=${ISOL:-1}; PY=/home/claude/vver/bin/python; $PY cmpev.py $P $2 $O 2>&1 | tail -1
eval $(python3 -c "import json;d=json.load(open('code/$P/info.json'));print('F=%s FN=%s PA=%s I=%s'%(d['file'],d['fn'],d['params'],d['instance']))")
s=$(date +%s); JAX_PLATFORMS=cpu nice -n 8 taskset -c ${CC:-3} $PY /home/claude/research-index/verify.py compare-evaluators --instance-file /home/claude/qmbl/data/$I.json --state jax:$PWD/$F:$FN --params $PWD/$PA --configs $PWD/$O/candidate.npz --chunk-size ${CS:-1} $X --out $PWD/$O/replay.json > $O/log 2>&1; echo "$P compare rc=$? $(( $(date +%s)-s )) s"; tail -c 1500 $O/log
