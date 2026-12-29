#!/bin/bash
# One frozen command for launch and continuation. run_pair.py refuses a second writer or a completed pair.
set -eu
cd "$(dirname "$0")"
run="$PWD"
INDEX="$run/index"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=6 OMP_WAIT_POLICY=PASSIVE JAX_ENABLE_X64=true
export PYTHONPATH="$INDEX/verifier:$run/deps:$(python -m site --user-site)"
cd entry
test "$(cat "$INDEX/verifier/REVISION")" = "$(cat ../verifier_commit)"
sha256sum -c ../entry.sha256
python "$INDEX/verify.py" --pins
date -u
exec nice -n 6 python -u "$INDEX/verify.py" pair --instance-file instance.json --state c:square.so --params square.dat \
 --configs ref-57013.npz --spin-guide state.npz --spin-hybrid --spin-host-dedup --spin-compact --spin-trace \
 --host-chunk 8192 --chunk-size 4096 --seeds 3324911349 3577431295 --max-hours 90 --dir "$run/results"
