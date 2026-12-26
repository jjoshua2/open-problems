# Source from the HEG research root.
source motion/env.sh
export PYTHONPATH=gamma91:$PYTHONPATH
export JAX_PLATFORMS=cpu JAX_ENABLE_X64=1 CUDA_VISIBLE_DEVICES='' XLA_PYTHON_CLIENT_PREALLOCATE=false
mkdir -p work/gamma91 gamma91/data
jax_cpu() { nice -n 12 taskset -c "${HEG_CORES:-16,18,20,22}" "${HEG_JAX_PYTHON:-/tmp/qmbl-jax-venv/bin/python}" "$@"; }
