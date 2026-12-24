# CPU only. Source this in the HEG research root.
export CUDA_VISIBLE_DEVICES='' OMP_NUM_THREADS=4 OMP_THREAD_LIMIT=4
source day/env.sh
export PYTHONPATH=grid:$PYTHONPATH
export VECLIB_MAXIMUM_THREADS=1 BLIS_NUM_THREADS=1
mkdir -p work/grid grid/data
