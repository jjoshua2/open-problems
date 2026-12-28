set -eu
seed="$1"
driver="${D:-acceptance}"
taskset -c "${CORES:-7,8}" python "$driver/parity.py" state.npz "out/hold-$seed.npz" > "parity-$seed.json"
cat "parity-$seed.json"
python "$V/op_verify.py" logpsi-check --state "jax:$driver/state.py:build" --params state.npz --configs "ref-$seed.npz" --instance-file instance.json --out "cli-$seed.json"
