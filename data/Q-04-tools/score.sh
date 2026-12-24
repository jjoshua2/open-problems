#!/usr/bin/env bash
# One verifier run of one cell.
# Usage: VERIFIER=<checkout> PY=<venv python> score.sh <entry code folder> <instance name> <seed> <samples> <cores> <out stem> <instance.json> [chunk, default 4]
#   SECOND=1 adds --second: one-electron moves and the other local-energy code
#   e.g. score.sh code/qmbl-heg3d-beyond-modes sc_14_P_7_7_60 901 4096 0,1 out/timing instance.json
set -euo pipefail
inst=$(realpath "$7"); out=$(realpath -m "$6"); mkdir -p "$(dirname "$out")"; cd "$1"; I=states/$2
export JAX_ENABLE_X64=1
S=(--instance-file "$inst" --state jax:state.py:build --params "$I/params.npz")
taskset -c "$5" "$PY" "$VERIFIER/op_verify.py" score "${S[@]}" --seed "$3" --min-samples "$4" --max-hours 4 \
  --chunk-size "${8:-4}" ${SECOND:+--second} --out "$out.json" > "$out.log" 2>&1
