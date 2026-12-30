#!/bin/bash
# Run in research/heg-periodic-fields from a fresh shell, outside the native ulimit.
# Required INDEX and VPY point to the research-index root and CPU verifier Python.
set -euo pipefail
: "${INDEX:?}" "${VPY:?}"
export CUDA_VISIBLE_DEVICES='' JAX_PLATFORMS=cpu JAX_ENABLE_X64=1
export OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 OMP_WAIT_POLICY=PASSIVE
export MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export XLA_FLAGS='--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1'
unset OMP_PLACES OMP_PROC_BIND PYTHONPATH
export PYTHONDONTWRITEBYTECODE=1
cores=${HEG_CORES:-16,18,20,26}
here=$PWD/window21/data
dir=$PWD/work/window21
key=$1
case "$key" in
    rounds|refit*|star*|fine*|together*|deeper|annular*|regular*|restrained*) source=$dir/rounds/state.py ;;
    *) source=$PWD/window21/"$key".py ;;
esac
cmd=$2
seed=$3
run=$dir/"$key"${cmd}$seed
test -f "$source" && test -f "$here/$key.npz" || exit 1
test -x "$VPY" && test -f "$INDEX/verify.py" || exit 1
# For a historical replay set HEG_REPLAY_REV and use the matching frozen INDEX.
current=248067cfa4da20afa2d92c50c1670c1254aa2b9b
pin=${HEG_REPLAY_REV:-$current}
nice -n 19 taskset -c "$cores" "$VPY" "$INDEX/verify.py" --pins | grep -Fx "research-stable $pin"
if [[ "$cmd" == upstream ]]; then
    "$VPY" "$INDEX/verify.py" --pins | grep -Fx 'upstream 83528b6fd8fe40032b6ff8f5d33c30b8a3db42be'
fi
arg=(--instance-file "$here/instance30.json" --state "jax:$source:build" --params "$here/$key.npz")
case "$pin" in
    "$current")
        # Research 2.10.0 auto-selects acceleration. Standard new evidence
        # uses the packaged state, a single worker and both crowd checks.
        worker=(--plain --chunk-size "${CHUNK:-2}" --heg-residuals) ;;
    9d3ac1701450cee06016a8e7cb9c863ca7537dc0|0cc96966e85493fce7f28d19c43e365bd15eec0d|c33ce403b20e71c6776f03eab727efa4cd9f1f0a)
        worker=(--heg-workers "${JOBS:-2}" --chunk-size "${CHUNK:-2}" --heg-residuals) ;;
    *) echo "Check AGENTS.md and the new pin before use." >&2; exit 1 ;;
esac
case "$cmd" in
    point) action=(window21/point.py "$source" "$key") ;;
    signed) action=(window21/signed21.py "$source" "$key") ;;
    probe) action=("$INDEX/verify.py" probe "${arg[@]}" --seed "$seed" --out "$run.json") ;;
    screen) action=("$INDEX/verify.py" score "${arg[@]}" --seed "$seed" --out "$run.json"
        --min-samples "${COUNT:-4096}" "${worker[@]}" --progress "$run.progress" --max-hours "${HOURS:-2}" "${@:4}") ;;
    pair) action=("$INDEX/verify.py" pair "${arg[@]}" --seeds "$seed" "$4" --configs "$here/${key}ref.npz"
        --dir "$run" --max-hours "${HOURS:-8}" "${worker[@]}") ;;
    upstream) action=("$INDEX/verify.py" --upstream pair "${arg[@]}" --seeds "$seed" "$4"
        --configs "$here/${key}ref.npz" --dir "$run" --max-hours "${HOURS:-5}" --chunk-size "${CHUNK:-2}") ;;
    *) exit 2 ;;
esac
if [[ ${HEG_SHOW_COMMAND:-0} == 1 ]]; then
    printf '%q ' "$VPY" -u "${action[@]}"
    printf '\n'
    exit 0
fi
exec nice -n 19 taskset -c "$cores" python3 window21/guard.py "$run.resources" "$VPY" -u "${action[@]}"
