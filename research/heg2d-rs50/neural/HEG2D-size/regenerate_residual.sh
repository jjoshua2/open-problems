#!/bin/bash
set -eo pipefail
cd "$(dirname "$0")"
source env.sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=3
bash compile.sh
bash star_compile.sh
g++ -shared -fPIC -O3 cell_radial.cpp -o cell_radial.so
python residual_lock.py
bash residual_sample.sh "$@"
python residual_draw.py fourth "$@"
python residual_more.py
python residual_draw.py fifth "$@"
python - <<'PY'
import star_bank as b
for name in ('s22','s42','t19','t22','t30'):b.generate(name,[4,8])
PY
python residual_polar.py s22 s42 t19 t22 t30
python residual_edge.py s22 s42 t19 t22 t30
python residual_flat.py
python residual_bank.py trishort30:8 trishort42:8 metric:16 tri42:16 dense:16 trishort16:8 trishort50:8
python residual_score.py
python residual_readout.py
python residual_audit.py
python residual_noise.py
python residual_final.py
python replay_residual.py
