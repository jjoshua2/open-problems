#!/usr/bin/env bash
# Two full-budget verifier runs of the capped 42-electron state at rs 50 (upstream PR #20), then combine.
# Usage: VERIFIER=<verifier checkout> CODE=<open-problems checkout at ceb592c3> PY=<venv python> OUT=<folder> ./run.sh
# The seeds are fixed here to the ones that were drawn from /dev/urandom before the runs started.
set -euo pipefail
OUT=$(realpath "$OUT")
cd "$CODE/qmbl-heg2d-sjb/capped"
I=states/square_42_P_21_21_50
export JAX_ENABLE_X64=1
S=(--instance-file $I/instance.json --state jax:state_ext_nbf.py:build --params $I/params.npz)
echo "4bfe16a569f3cd65fff132fb468128cd919ac0c7344314f03bd81eb318a8df9d  $I/params.npz" | sha256sum -c
"$PY" "$VERIFIER/op_verify.py" logpsi-check "${S[@]}" --configs $I/configs.npz > "$OUT/logpsi-check.txt"
score() {  # cores seed
  taskset -c "$1" "$PY" "$VERIFIER/op_verify.py" score "${S[@]}" --seed "$2" --min-samples 65536 --max-hours 4 \
    --chunk-size 4 --out "$OUT/score_$2.json" > "$OUT/score_$2.log" 2>&1
}
score 0,1 1316535008 & a=$!
score 2,3 1123803077 & b=$!
wait $a; wait $b
"$PY" "$VERIFIER/op_verify.py" combine --instance-file $I/instance.json \
  "$OUT/score_1316535008.json" "$OUT/score_1123803077.json" --out "$OUT/entry.json"
