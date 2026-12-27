#!/bin/bash
# snapshot the shared checkpoint by matrix size, so each fit keeps its latest state
cd /workspace/x_shastry_cpu/big
while true; do
  if [ -f ckpt_fit.npz ]; then
    n=$(/workspace/hubbard/venv/bin/python -c "import numpy as np; print(np.load('ckpt_fit.npz')['f'].shape[0])" 2>/dev/null)
    [ -n "$n" ] && cp -f ckpt_fit.npz snap_${n}.npz
  fi
  sleep 20
done
