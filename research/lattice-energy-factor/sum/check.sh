#!/bin/sh
# sh check.sh name state.npz numbers.json VERIFIER_DIR PYTHON [Family/instance]      writes entry/<name>/ and runs the verifier's logpsi-check on the JAX state
cd "$(dirname "$0")/sum2"; H=$PWD; OMP_NUM_THREADS=2 $5 make_entry.py $2 $3 ../entry/$1 && cd $4 && OMP_NUM_THREADS=2 $5 op_verify.py logpsi-check --instance-file instances/${6:-Heisenberg/$1_P}.json --state jax:$H/state.py:build --params $H/../entry/$1/state.npz --configs $H/../entry/$1/configs.npz 2>/dev/null > $H/../entry/$1/check.txt; grep pass $H/../entry/$1/check.txt
