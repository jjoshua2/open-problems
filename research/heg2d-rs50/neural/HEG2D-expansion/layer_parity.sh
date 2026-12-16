set -eu
: "${VERIFIER:?Set VERIFIER to the checkout of quantum-many-body-leaderboard/verifier}"
s=58_P_29_29_30
p=models/$s
python layer_fixture.py
python "$VERIFIER/op_verify.py" logpsi-check --instance-file "instances/$s.json" --state jax:state_transfer.py:build --params "$p/params.npz" --configs "$p/layer_configs.npz" > "$p/layer_parity.json"
cat "$p/layer_parity.json"
