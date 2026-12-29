#!/bin/sh
cd "$(dirname "$0")"
export JAX_PLATFORMS=cpu JAX_ENABLE_X64=true OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONUNBUFFERED=1
exec nice -n 19 /workspace/hub171/venv-rs262/bin/python /tmp/ri-next-idx-20261229/verify.py score --instance-file instance.json --state c:libfast.so --params state.bin --host-chunk 8192 --chunk-size 4096 --seed 401 --spin-burn 256 --min-samples 4096 --max-hours 0.5 --progress ../checks/pilot.progress --out ../checks/pilot.json
