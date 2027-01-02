#!/bin/bash
# Launch or resume the same frozen pair. Research only.
set -u
cd /workspace/sc27-rs2-pair-v211 || exit 1
exec 8>runner.lock
flock -n 8 || { echo "pair already running"; exit 1; }
export INDEX=/workspace/sc27-rs2-pair-v211/index
export JAX_PLATFORMS=cpu JAX_ENABLE_X64=true
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONUNBUFFERED=1 PYTHONDONTWRITEBYTECODE=1
export XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1"
# Saves occur at block boundaries; 30 min plus one block stays within an hour.
export QMBL_HEG_SAVE_EVERY_S=1800
sha256sum -c INPUTS.sha256 || exit 1
if /workspace/hub171/venv-rs262/bin/python -c '
import json, pathlib, sys
p=pathlib.Path("pair/summary.json")
if not p.exists(): sys.exit(1)
d=json.loads(p.read_text())
signal=d.get("passed") is False and type(d.get("returncode")) is int and d["returncode"]<0 and "score" not in d
sys.exit(1 if signal else 0)
'; then
 echo "pair/summary.json already has a final result; not reopening"; exit 1
fi
echo $$ > runner.pid
rm -f runner.rc
echo "===== $(date '+%F %T %Z') launch/resume pid=$$"
/workspace/bin/capped 2 research nice -n 19 /workspace/hub171/venv-rs262/bin/python -B /workspace/sc27-rs2-pair-v211/launch_pair.py pair \
  --instance-file instance.json --state jax:state.py:build --params params.npz --configs configs.npz \
  --chunk-size 16 --plain --seeds 27213301 27213303 --max-hours 30 --dir pair
rc=$?
echo "$rc" > runner.rc
echo "===== $(date '+%F %T %Z') exit rc=$rc"
exit "$rc"
