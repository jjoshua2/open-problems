#!/bin/sh
cd "$(dirname "$0")"
export JAX_PLATFORMS=cpu JAX_ENABLE_X64=true OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=3 MKL_NUM_THREADS=1 PYTHONUNBUFFERED=1
exec nice -n 19 /workspace/hub171/venv-rs262/bin/python /tmp/ri-next-idx-20261229/verify.py score --instance-file instance.json --state c:libfast.so --params state.bin --host-chunk 8192 --chunk-size 4096 --second --spin-chains 64 --spin-burn 256 --seed 402 --min-samples 4096 --max-hours 0.4 --progress ../checks/pilot2.progress --out ../checks/pilot2.json
