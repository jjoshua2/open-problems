#!/bin/bash
# capexport.sh INSTANCE CAND_DIR OUTNAME CORE
#   Export a CAPPED nbf state (Codex per-electron cap on 0.5 w |F_i|^2, threshold 4; jjoshua2/open-problems heg2d-rs50-grouped, Apache-2.0)
#   from an AUDITED capcheck candidate directory (CAND_DIR holds state.npz + the params.npz that passed caudit.py).
# v2, Grok Bot, 16 Dec 2026. Rewritten after v1 silently shipped the 49-parameter base checkpoint for 37_40 V9f_V3_bf:
#   v1 did not copy wbftables/ (+ v9.py/wbf.py/j3.py), nbf_export.py crashed after to_ext.py had written the base params.npz,
#   and v1's  grep '"pass": true'  matched to_ext's intermediate parity line, so the crash was reported as success.
# v2: set -euo pipefail, every step's exit code checked, parity read from the LAST JSON line only, and a hard guard that the
#   exported params are array-identical to the audited params (same keys, shapes, total count, bitwise values). The file
#   that is kept is byte-identical (same SHA-256) to the audited file; the run fails otherwise.
set -euo pipefail
die() { echo "CAPEXPORT FAILED [$OUTNAME]: $*" >&2; echo "FAILED: $* $(date)" > "$O/export.FAILED" 2>/dev/null || true; exit 1; }
[ $# -eq 4 ] || { echo "usage: capexport.sh INSTANCE CAND_DIR OUTNAME CORE" >&2; exit 2; }
I=$1; CAND=$(readlink -f "$2"); OUTNAME=$3; CORE=$4
S=/workspace/hubbard/heg/sjb; O=/workspace/qmbl-steps18/run/$OUTNAME; INST=/workspace/hubbard/heg/inst/HEG2D_$I.json
V=/workspace/hubbard/verifier/op_verify.py; PATCH=/workspace/hubbard/heg/codex_cb4d/capcheck/patch_cap.py
[ -f "$CAND/state.npz" ] && [ -f "$CAND/params.npz" ] || die "candidate dir lacks state.npz/params.npz: $CAND"
[ -f "$S/wbftables/$I.npz" ] || die "missing $S/wbftables/$I.npz"
[ -e "$O" ] && die "output dir $O exists; refusing to overwrite"
mkdir -p "$O"; cd "$O"
trap 'rc=$?; [ $rc -ne 0 ] && [ ! -f "$O/export.FAILED" ] && echo "FAILED rc=$rc $(date)" > "$O/export.FAILED"' EXIT
. /workspace/hubbard/venv/bin/activate
echo 800 > /proc/self/oom_score_adj
export HEG_INSTANCE=$INST JAX_PLATFORMS=cpu JAX_ENABLE_X64=1 NUMBA_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=$O:$S
cp "$CAND/state.npz" state.npz
cp "$CAND/params.npz" audited_params.npz
for f in state_ext_lean.py state_ext_nbf.py state_ext_nj.py nbf.py nj.py j3.py v9.py wbf.py nbf_export.py to_ext.py; do cp "$S/$f" . ; done
mkdir -p wbftables; cp "$S/wbftables/$I.npz" wbftables/
python "$PATCH" . > cap_patch.log 2>&1 || die "cap patch failed (cap_patch.log)"
cmp -s state_ext_nbf.py "$CAND/state_ext_nbf.py" || die "patched adapter differs from the audited candidate's adapter"
cp "$INST" instance.json
date > start.txt
taskset -c "$CORE" python ./nbf_export.py state.npz params.npz configs.npz > parity.log 2>&1 || die "nbf_export.py exit $? (parity.log)"
# parity = the LAST line of parity.log must be nbf_export's own JSON with pass true (to_ext's intermediate line does not count)
python - <<'PY' || die "final export parity not passing (parity.log)"
import json, sys
last = [l for l in open('parity.log').read().splitlines() if l.strip()][-1]
d = json.loads(last); sys.exit(0 if d.get('pass') is True and d.get('n', 0) >= 24 else 1)
PY
python -c "import numpy as np; q=dict(np.load('params.npz')); b=q.pop('bf_c', None); q.update({} if b is None or not np.any(b) else {'bf_c': b}); np.savez('params.npz', **q)" >> parity.log 2>&1 || die "bf_c strip failed"
# HARD GUARD: exported params == audited params (keys, shapes, counts, bitwise values); keep the audited bytes (same SHA-256)
python - <<'PY' > guard.log 2>&1 || die "params guard failed (guard.log)"
import numpy as np, hashlib, json, sys, shutil
h = lambda p: hashlib.sha256(open(p, 'rb').read()).hexdigest()
a, b = np.load('params.npz'), np.load('audited_params.npz')
ka, kb = sorted(a.files), sorted(b.files)
na, nb = sum(a[k].size for k in ka), sum(b[k].size for k in kb)
rep = {'exported_keys': ka, 'audited_keys': kb, 'exported_nparams': int(na), 'audited_nparams': int(nb),
       'exported_sha256': h('params.npz'), 'audited_sha256': h('audited_params.npz')}
ok = ka == kb and na == nb and all(a[k].shape == b[k].shape and a[k].dtype == b[k].dtype and np.array_equal(a[k], b[k]) for k in ka)
rep['arrays_identical'] = bool(ok)
if not ok: print(json.dumps(rep)); sys.exit(1)
if rep['exported_sha256'] != rep['audited_sha256']:
    shutil.copyfile('params.npz', 'params_reexport.npz'); shutil.copyfile('audited_params.npz', 'params.npz')
    rep['note'] = 'arrays bitwise identical, zip bytes differ (timestamps); params.npz replaced by the audited bytes, re-export kept as params_reexport.npz'
rep['final_sha256'] = h('params.npz'); rep['pass'] = rep['final_sha256'] == rep['audited_sha256']
print(json.dumps(rep)); sys.exit(0 if rep['pass'] else 1)
PY
sha256sum state_ext_nbf.py params.npz audited_params.npz configs.npz state.npz > sha256.txt
taskset -c "$CORE" python $V logpsi-check --instance-file instance.json --state jax:state_ext_nbf.py:build --params params.npz --configs configs.npz > official_logpsi.log 2>&1 || die "official logpsi-check exit $? (official_logpsi.log)"
python - <<'PY' || die "official logpsi-check not passing (official_logpsi.log)"
import json, sys, re
t = open('official_logpsi.log').read(); i = t.rfind('{\n') if '{\n' in t else t.find('{')
d = json.loads(t[t.find('{'):]) if t.strip().startswith('{') else json.loads(t[i:])
sys.exit(0 if d.get('pass') is True else 1)
PY
trap - EXIT; rm -f export.FAILED; touch export.ok
echo "export+guard+logpsi ok $(date)"
