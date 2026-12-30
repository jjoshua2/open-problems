set -eu
echo '8e336be49c7cf8d1728b4dc8ee56f996a06b0db3a2293643d99602665f719d3e  input/state.npz'|sha256sum -c -
mkdir -p work
cp input/* work/
cat response.cpp >> work/host.cpp
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=4
python - <<'PY'
from work import host_state
import numpy as np
data=np.load("input/configs.npz")
lp=host_state.build("input/state.npz")
err=abs(np.expm1(lp(data["x"])-data["logpsi"])).max()
print('parent reference',len(data['x']),err)
assert err<1e-6
PY
python draw.py 8 46025 8 8 24
