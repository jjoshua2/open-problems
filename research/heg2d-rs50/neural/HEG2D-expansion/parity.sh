set -eu
: "${VERIFIER:?Set VERIFIER to the checkout of quantum-many-body-leaderboard/verifier}"
for s in "$@";do
 key=$(cut -d_ -f1-5 <<< "$s")
 p=models/$s
 python fixture.py "$s"
 python "$VERIFIER/op_verify.py" logpsi-check --instance-file "instances/$key.json" --state jax:state_ext_lean.py:build --params "$p/params.npz" --configs "$p/configs.npz" > "$p/parity.json"
 cat "$p/parity.json"
done
