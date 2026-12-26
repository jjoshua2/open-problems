# Source from research/heg-periodic-fields in a clean login shell.
set -euo pipefail
unset PYTHONPATH
export INDEX="${INDEX:-/tmp/heg-cap-index}"
export QMBL_VERIFIER_CACHE="$PWD/work/starpair/verifier-cache"
export CUDA_VISIBLE_DEVICES='' JAX_PLATFORMS=cpu JAX_ENABLE_X64=1 XLA_PYTHON_CLIENT_PREALLOCATE=false
export OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export NUMBA_NUM_THREADS=1 OMP_WAIT_POLICY=PASSIVE NUMEXPR_NUM_THREADS=1 RAYON_NUM_THREADS=1
export UV_CONCURRENT_INSTALLS=1 UV_CONCURRENT_BUILDS=1 UV_CONCURRENT_DOWNLOADS=2
ulimit -v 17500000
CPU=(nice -n 16 taskset -c "${HEG_CORES:-16,18,20,22}")
R="${RESEARCH_PYTHON:-$HOME/.venvs/qmbl-research/bin/python}"
UP="${UPSTREAM_PYTHON:-$PWD/work/starpair/up/bin/python}"
I=starpair/data/sc_14_P_7_7_30.json
STATE=jax:starpair/state14.py:build
W=shells/star14_30.npz
REF=starpair/data/reference14.npz
PAIR=(pair --instance-file "$I" --state "$STATE" --params "$W" --configs "$REF" --chunk-size 16)
