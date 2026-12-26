set -euo pipefail
source grid/env.sh
export PYTHONPATH=motion:guide31:$PYTHONPATH JAX_PLATFORMS=cpu
export CUDA_VISIBLE_DEVICES='' OMP_THREAD_LIMIT=4 OMP_NUM_THREADS=4
ulimit -v 17500000
mkdir -p work/motion motion/data
