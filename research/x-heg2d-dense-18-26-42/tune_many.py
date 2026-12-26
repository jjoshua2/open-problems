import os, sys
os.environ.setdefault('OMP_NUM_THREADS','1')
sys.path.insert(0, '/workspace/x_heg2d_dense/src/qmbl-heg2d-pair-motion/train')
import numpy as np
from model import make_cfg
from engine import Engine
tag, nup, rs = sys.argv[1], int(sys.argv[2]), float(sys.argv[3])
p = {k: np.asarray(v, float) for k, v in np.load(f'/workspace/x_heg2d_dense/src/research/dense-2d-gas/pair-motion/params/{tag}.npz').items()}
nl = sum(k.startswith('ws') for k in p)
c = make_cfg(nup=nup, ndn=nup, rs=rs, K=p['u'].shape[1], npw=p['pw'].shape[0], H=p['b0'].size, layers=nl,
             As=p['ws0'].shape[2], Av=p['wv0'].shape[2], At=p['wt0'].shape[2], Mv=p['P0'].shape[0], Mt=p['Pt0'].shape[0], Mx=p['X10'].shape[0])
E = Engine(c, p, 'float')
L = c.L * c.rs
rng = np.random.default_rng(7)
x = rng.uniform(size=(64, 2*c.n)) * L
cap2 = 25 * (5 / c.rs) ** 1.55
for tau in [0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2]:
    x, a = E.sample(p, x, tau, 30, cap2, 3)
    print(tag, 'tau', tau, 'acc', round(float(a), 3), flush=True)
