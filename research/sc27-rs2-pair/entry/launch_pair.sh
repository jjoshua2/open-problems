#!/bin/sh
# Research-stable pin c33ce403 (index fe07f877) pair of the frozen sc_27 rs 2 trained state
# (states/trained/rs2_after_step1.txt, sha256 87ffdf41...). Research only.
# Timing basis (Dec 29): first sampler short run 2000 burn moves in 540.6 s, 4096 samples by 906.7 s
#   -> ~1.8 h at 65,536 samples. Second sampler burn is 54,000 one-electron moves (minimum), measured
#   13.48 s per 50-move window -> ~4.0 h burn, plus production -> ~6-7 h. --max-hours 12 per sampler.
cd "$(dirname "$0")"
export INDEX=/workspace/sc27-index-latest JAX_PLATFORMS=cpu JAX_ENABLE_X64=true
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONUNBUFFERED=1
export XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1"
exec nice -n 19 /workspace/hub171/venv-rs262/bin/python "$INDEX/verify.py" pair \
  --instance-file instance.json --state jax:state.py:build --params params.npz --configs configs.npz \
  --chunk-size 16 --heg-workers 2 --heg-residuals \
  --seeds 27212291 27212293 --max-hours ${MAX_HOURS:-12} --dir pair-sc27rs2-001
