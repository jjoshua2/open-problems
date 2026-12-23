#!/usr/bin/env bash
# Two full-budget verifier runs of the capped 37-electron state at rs 75 (upstream PR #22), then combine.
# Usage: VERIFIER=<verifier checkout> CODE=<open-problems checkout at ceb592c3> PY=<venv python> OUT=<folder> ./run.sh
# The seeds are fixed here to the ones that were drawn from /dev/urandom before the runs started.
set -euo pipefail
OUT=$(realpath "$OUT")
cd "$CODE/qmbl-heg2d-sjb/capped"
I=states/square_37_P_37_0_75
export JAX_ENABLE_X64=1
S=(--instance-file $I/instance.json --state jax:state_ext_nbf.py:build --params $I/params.npz)
echo "0adeef0c104365f4d0c1b6d26cc165d4c2207074a9f95ca26e4f0364a412bb2f  $I/params.npz" | sha256sum -c
"$PY" "$VERIFIER/op_verify.py" logpsi-check "${S[@]}" --configs $I/configs.npz > "$OUT/logpsi-check.txt"
score() {  # cores seed
  taskset -c "$1" "$PY" "$VERIFIER/op_verify.py" score "${S[@]}" --seed "$2" --min-samples 65536 --max-hours 4 \
    --chunk-size 4 --out "$OUT/score_$2.json" > "$OUT/score_$2.log" 2>&1
}
score 0,1 2841531597 & a=$!
score 2,3 27594486 & b=$!
wait $a; wait $b
"$PY" "$VERIFIER/op_verify.py" combine --instance-file $I/instance.json \
  "$OUT/score_2841531597.json" "$OUT/score_27594486.json" --out "$OUT/entry.json"
