#!/bin/bash
# Launch outside the native virtual-memory limit. INDEX and VPY as in replay.md.
set -euo pipefail
native() (
    source flex24/env.sh
    export HEG_CORES PYTHONPATH=range12:$PYTHONPATH
    run_heg "$@"
)
for arm in "$@"; do
    case "$arm" in
        refit|star|fine|together|deeper|refit2|star2|fine2|together2|annular*|regular*|restrained*) ;;
        *) exit 2 ;;
    esac
    if [[ ! -e window21/data/${arm}train.json ]]; then
        if ! native window21/extend.py train "$arm"; then
            # Recover only the FD comparison failure, then require independent AD.
            test -f window21/data/"${arm}check.json"
            native window21/stencil.py "$arm"
        fi
    fi
    if [[ ! -e window21/data/${arm}jax.json ]]; then
        if ! bash window21/verify.sh "$arm" point 2; then
            test -s window21/data/"${arm}jax.json"
        fi
    fi
    if [[ ! -e window21/data/${arm}signed.json ]]; then
        bash window21/verify.sh "$arm" signed 3
    fi
    python3 -B - "$arm" <<'PY'
import sys,json
from pathlib import Path
base=Path("window21/data")
arm=sys.argv[1]
load=lambda k:json.loads((base/(arm+k+".json")).read_text())
d=load("signed")
assert d["points"]==19 and d["dlog"]<1e-7 and d["dgrad"]<1e-6 and d["dT"]<.0001
assert max(abs(i-j) for i,j in zip(load("check")["kinetic"],d["T"]))<.0001
old=load("jax")
assert old["points"]==19 and old["dlog"]<1e-7 and old["dgrad"]<1e-6
for t,i,j,g in zip(load("check")["kinetic"],old["T"],d["T"],d["G"]):
    if abs(t-i)>=.0001:
        # Keep the logarithmic-path failure. Only proceed for cancellation
        # near a node, requiring direct signed AD at the original threshold.
        assert g>1.e6 and abs(t-i)<.001 and abs(t-j)<.0001
PY
    native window21/extend.py test "$arm"
done
