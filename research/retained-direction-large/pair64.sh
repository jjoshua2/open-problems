set -eu
: "${V:?set V to the absolute verifier path}"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=9 OMP_WAIT_POLICY=PASSIVE PYTHONUNBUFFERED=1 JAX_ENABLE_X64=true
cd candidate64
python "$V/run_pair.py" --instance-file "$V/instances/Heisenberg/pyrochlore-2x2x4_64_P.json" \
  --state c:host.so --params state.dat --configs configs.npz --spin-guide ../sp/64.npz \
  --spin-compact --spin-diagnostics --host-chunk 8192 --chunk-size 4096 \
  --seeds 181215301 181215302 --max-hours 4 --dir "$1"
