#!/usr/bin/env bash
# runk.sh PR SEED CORES [args]: score with the C++ kernel (vfast.py)
cd /home/claude/q04; P=$1 SEED=$2 C=$3; shift 3
case "$1" in ver=*) export VERIFIER=${1#ver=}; TAG=v_$SEED; shift;; esac   # another copy of the verifier (a draft change), not the official one
case "$1" in old5) export VERIFIER=/home/claude/viss5; TAG=r_$SEED; shift; set -- "$@" --heg-burnin-refresh;; esac   # the older branch heg-burnin-refresh-issue5
case "$1" in burn=*) export QBURN=${1#burn=}; TAG=b${QBURN}_$SEED; shift;; esac   # diagnostic with a longer burn-in, not the official setting
python3 -c "
import json,hashlib,sys
r=([x for x in json.load(open('rows.json')) if x['pr']==int('$P')]+[dict(checkpoint_sha256=json.load(open('code/$P/info.json'))['sha'])])[0]
sys.exit(hashlib.sha256(open('code/$P/ck.npz','rb').read()).hexdigest()!=r['checkpoint_sha256'])" || { echo "$P $SEED STALE weights, not run" >> out/done.txt; exit 1; }
eval $(python3 -c "import json;d=json.load(open('code/$P/info.json'));print('F=%s FN=%s PA=%s I=%s'%(d['file'],d['fn'],d['params'],d['instance']))")
mkdir -p out/$P; T=${TAG:-k_$SEED}; case $P in 19|21) export KM=revrev;; 74|139|141) export KG=1;; esac; export OMP_WAIT_POLICY=passive JAX_ENABLE_X64=1 PYTHONUNBUFFERED=1; s=$(date +%s)
N=$(python3 -c "import re;a=re.findall(r'_[PO]_(\d+)_(\d+)','$I')[0];print(int(a[0])+int(a[1]))"); [ -z "$CH" ] && { CH=16; [ $N -ge 40 ] && CH=8; [ $N -ge 60 ] && CH=4; [ $N -ge 100 ] && CH=2; case $I in HEG3D*) [ $N -ge 60 ] && CH=2; [ $N -ge 100 ] && export KG=1;; esac;  # KG: the kernel answers in the gates (JAX would take hours)
  }
taskset -c $C /home/claude/vver/bin/python vfast.py $P score --instance-file /home/claude/qmbl/data/$I.json --state jax:$F:$FN --params $PA --seed $SEED --max-hours 24 --chunk-size ${CH:-16} --progress out/$P/$T.prog --out out/$P/$T.json "$@" >> out/$P/$T.log 2>&1
echo "$P $T rc=$? wall=$(( $(date +%s)-s ))" >> out/done.txt
