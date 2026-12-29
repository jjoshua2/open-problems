#!/bin/bash
# Compare the existing unmodified executable, a conservative recompile and JAX x64.
set -euo pipefail
: "${VPY:?}" "${INDEX:?}"
src=work/window21/rounds/train
dir=work/window21/strict
mkdir "$dir"
cp "$src/engine.cpp" "$dir/"
sed 's/-O3 -march=native /-O2 -march=native -fno-strict-aliasing -fno-math-errno /' "$src/engine.py" > "$dir/engine.py"
(
  source flex24/env.sh
  export PYTHONPATH=range12:$PYTHONPATH
  run_heg window21/precision21.py prepare "$@"
)
export JAX_ENABLE_X64=1 OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1
export XLA_FLAGS='--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1'
unset OMP_PLACES OMP_PROC_BIND PYTHONPATH
"$VPY" -B "$INDEX/verify.py" --pins
python3 -B window21/guard.py "$dir/build.resources" "$VPY" -B -u window21/precision21.py compare "$@"
