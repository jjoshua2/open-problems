#!/usr/bin/env bash
# SPDX-License-Identifier: Apache-2.0
# Usage: VERIFIER=/path/to/verifier bash score.sh 58_P_29_29_30 [base|layer]
set -eu
: "${VERIFIER:?Set VERIFIER to the checkout of quantum-many-body-leaderboard/verifier}"
s=${1:-58_P_29_29_30}
variant=${2:-base}
case "$variant" in
  base) state=state_ext_lean.py ;;
  layer) state=state_transfer.py ;;
  *) echo 'Choose base or layer' >&2; exit 2 ;;
esac
key=$(cut -d_ -f1-5 <<< "$s")
file=instances/$key.json
params=models/$s/params.npz
out=scores/$s/$variant
mkdir -p "$out"
export JAX_ENABLE_X64=1
for seed in 1 2; do
    args=()
    if [ "$seed" = 2 ]; then args+=(--second); fi
    python "$VERIFIER/op_verify.py" score --instance-file "$file" --state "jax:$state:build" --params "$params" --seed "$seed" --min-samples 65536 "${args[@]}" --out "$out/$seed.json"
done
python "$VERIFIER/op_verify.py" combine --instance-file "$file" "$out/1.json" "$out/2.json" --out "$out/combined.json"
