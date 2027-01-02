#!/bin/bash
set -u
cd /workspace/sc27-submit-20270102/upstream-8g || exit 1
exec 8>runner.lock
flock -n 8 || exit 1
export INDEX=/workspace/sc27-submit-20270102/index
export PYTHONPATH=/workspace/hubbard/hubbard_sweep/nk_site
export JAX_PLATFORMS=cpu JAX_ENABLE_X64=true
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONUNBUFFERED=1 PYTHONDONTWRITEBYTECODE=1
export XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1"
sha256sum -c INPUTS.sha256 || exit 1
P=/workspace/hub171/venv-rs262/bin/python
echo "reuse passed logpsi-check in logpsi.log"
rm -f runner.rc
exec /workspace/bin/capped 8 research taskset -c 0-2,6-7 nice -n 10 bash -c '
 date "+%F %T %Z score start"
 /workspace/hub171/venv-rs262/bin/python -B "$INDEX/verify.py" --upstream score --instance-file instance.json --state jax:state.py:build --params params.npz --chunk-size 16 --seed 27270102 --min-samples 16384 --max-hours 4 --progress score.progress --out score.json > score.log 2>&1
 rc=$?
 echo "$rc" > runner.rc
 date "+%F %T %Z end"
 exit $rc
'
