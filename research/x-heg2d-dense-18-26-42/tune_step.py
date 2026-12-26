import os, sys
os.environ.setdefault('OMP_NUM_THREADS','1')
sys.path.insert(0, '/workspace/x_heg2d_dense/src/qmbl-heg2d-pair-motion/train')
import numpy as np
from model import make_cfg
from engine import Engine
p = {k: np.asarray(v, float) for k, v in np.load('/workspace/x_heg2d_dense/src/research/dense-2d-gas/pair-motion/params/18b0.1.npz').items()}
nl = sum(k.startswith('ws') for k in p)
c = make_cfg(nup=9, ndn=9, rs=0.1, K=p['u'].shape[1], npw=p['pw'].shape[0], H=p['b0'].size, layers=nl,
             As=p['ws0'].shape[2], Av=p['wv0'].shape[2], At=p['wt0'].shape[2], Mv=p['P0'].shape[0], Mt=p['Pt0'].shape[0], Mx=p['X10'].shape[0])
E = Engine(c, p, 'float')
Ed = Engine(c, p, 'double')
L = c.L * c.rs
rng = np.random.default_rng(7)
x = rng.uniform(size=(128, 36)) * L
cap2 = 25 * (5 / c.rs) ** 1.55
print('cap2', cap2, 'L', L)
for tau in (1e-4, 3e-4, 1e-3, 3e-3, 1e-2):
    x, a = E.sample(p, x, tau, 40, cap2, 3)
    print('tau', tau, 'acc', a)
