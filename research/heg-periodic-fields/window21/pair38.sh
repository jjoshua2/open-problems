#!/bin/bash
# Use checked inputs from the frozen #38 revision. No entry branch is touched.
set -euo pipefail
: "${INDEX:?}" "${VPY:?}"
D=$PWD/work/window21/pr38
mkdir -p "$D"
rev=8bf350343b417d6038f1da7d830580800996e9c5
git -C ../.. show "$rev":qmbl-heg2d-21p30-upgrade/state.py > "$D/state.py"
git -C ../.. show "$rev":qmbl-heg2d-21p30-upgrade/states/square_21_P_21_0_30/params.npz > "$D/params.npz"
cp window21/data/instance30.json "$D/instance.json"
(
 cd "$D"
 sha256sum -c - <<'HASH'
53a5f086c406b0bd32dddf56378bb3418fea70375cc744c60e9c55b19fbd202e  state.py
197f11496c7b29db6b1ce499db988120b8cc73a3ad6916aca1d8c516d0380d9c  params.npz
eb84c4720583c78ccd9aa7df274e7402cdffd0cc58cd8dc2a8d617b351c7b310  instance.json
HASH
)
if [[ "$1" == prepare ]]; then
    exit 0
fi
export CUDA_VISIBLE_DEVICES='' JAX_PLATFORMS=cpu JAX_ENABLE_X64=1
export OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 OMP_WAIT_POLICY=PASSIVE
export MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export XLA_FLAGS='--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1'
unset OMP_PLACES OMP_PROC_BIND PYTHONPATH
export PYTHONDONTWRITEBYTECODE=1
cores=${HEG_CORES:-16,18,20,26}
nice -n 19 taskset -c "$cores" "$VPY" "$INDEX/verify.py" --pins |
    grep -Fx 'research-stable 9d3ac1701450cee06016a8e7cb9c863ca7537dc0'
[[ "$1" == pair ]]
exec nice -n 19 taskset -c "$cores" python3 window21/guard.py "$D/pair.resources" "$VPY" -u "$INDEX/verify.py" pair \
    --state "jax:$D/state.py:build" --params "$D/params.npz" --instance-file "$D/instance.json" \
    --seeds 2026122701 2026122702 --heg-workers 3 --chunk-size 2 --heg-residuals --max-hours 5 --dir "$D/pair"
