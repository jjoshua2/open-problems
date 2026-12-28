set -eu
seed="$1"
kind=hold
if [ "$seed" = 94567 ]; then kind=direct; fi
driver="${D:-acceptance}"
taskset -c "${CORES:-7,8}" python "$driver/parity.py" state.npz "out/$kind-$seed.npz" > "parity-$seed.json"
cat "parity-$seed.json"
python "$V/op_verify.py" logpsi-check --state "jax:$driver/state.py:build" --params state.npz --configs "ref-$seed.npz" --instance-file instance.json --out "cli-$seed.json"
