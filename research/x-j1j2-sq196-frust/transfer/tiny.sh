set -eu
g++ -O3 -march=native -fno-math-errno -fopenmp -shared -fPIC tiny.cpp -o tiny.so
python tiny.py >tiny.json
for ratio in 0.05 1
do
 python run.py tiny.npz out/tiny-$ratio.npz 55143 "$ratio" --steps 2048 --chains 32 --burn 64
done
python - <<'PY'
import json,numpy as np
target=json.load(open('tiny.json'))['exact_energy_per_site']
for ratio in ('0.05','1'):
    e=np.load('out/tiny-'+ratio+'.npz')['o'][...,4]/16
    z=(e.mean()-target)/(e.mean(1).std(ddof=1)/np.sqrt(len(e)))
    print('direct fraction',ratio,'residual in chain SE',z)
    assert abs(z)<4
PY
