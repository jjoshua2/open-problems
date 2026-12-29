#!/bin/bash
# Run in research/heg-periodic-fields in the git worktree.
set -euo pipefail
source flex24/env.sh
PIN=feb32fbdaeeee386b8d81034cb35e77aefdba446
BASE=$PWD/work/window21
D=$BASE/rounds
OUT=$PWD/window21/data
mkdir -p "$BASE" "$OUT"
case "${1:-}" in
    prepare)
        test ! -e "$D"
        mkdir "$D"
        git -C ../.. archive "$PIN":qmbl-gas-rounds state.py train states/HEG2D/square_21_P_21_0_5 | tar -x -C "$D"
        cd "$D"
        # Keep the source checkout and its prior .so files untouched.
        sed -i "s/real='float'/real='double'/g; s/ -ffast-math / /g" train/engine.py
        sed -i 's/\.astype(np.float32)//g' train/train.py
        # Only the cell geometry and radial functions are used for liquid carry.
        # Use their NumPy equivalents so native jobs create no accelerator runtime.
        sed -e '/^def build(instance):/,$d' -e '/^import jax$/d' \
            -e 's/^import jax.numpy as jnp$/import numpy as jnp/' \
            -e '/^jax.config.update/d' state.py > native_cell.py
        sed -i 's/^from state import /from native_cell import /' train/{engine,second,theory}.py
        test "$(grep -c "real='double'" train/engine.py)" = 2
        ! grep -nE 'ffast-math|np.float32' train/{train,engine}.py
        sha256sum state.py native_cell.py train/{engine.cpp,engine.py,carry.py,train.py,cell.py,second.py,theory.py} states/HEG2D/square_21_P_21_0_5/params.npz > "$BASE/source.sha256" ;;
    train)
        cd "$D"
        sha256sum -c "$BASE/source.sha256"
        run_heg -c 'import numpy as np, json, sys; x=json.load(open(sys.argv[1])); a=np.load("states/HEG2D/square_21_P_21_0_5/params.npz",allow_pickle=False); np.savez("train/from5.npz",instance=json.dumps(x),**{"p_"+k:a[k] for k in a.files})' "$OUT/instance5.json"
        cd train
        test ! -e "$BASE/P/train.done"
        run_heg cell.py "$PWD/from5.npz" "$OUT/instance30.json" "$BASE/P" --liquid --iters 60 --walkers 2048 --nw 2048 --train='--seed 21030' --until train ;;
    *) echo 'Use prepare and then train' >&2; exit 2 ;;
esac
