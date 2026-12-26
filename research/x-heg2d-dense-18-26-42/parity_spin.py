import os, sys, importlib.util
os.environ.setdefault('OMP_NUM_THREADS','1')
sys.path.insert(0, '/workspace/x_heg2d_dense/src/qmbl-heg2d-pair-motion/train')
import numpy as np
from model import make_cfg
from engine import Engine, SpinZero

def load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m
st = load('/workspace/x_heg2d_dense/src/qmbl-heg2d-pair-motion/state.py', 'st')
p = {k: np.asarray(v, float) for k, v in np.load('/workspace/x_heg2d_dense/src/research/dense-2d-gas/pair-motion/params/18b0.1.npz').items()}
nl = sum(k.startswith('ws') for k in p)
c = make_cfg(nup=9, ndn=9, rs=0.1, K=p['u'].shape[1], npw=p['pw'].shape[0], H=p['b0'].size, layers=nl,
             As=p['ws0'].shape[2], Av=p['wv0'].shape[2], At=p['wt0'].shape[2], Mv=p['P0'].shape[0], Mt=p['Pt0'].shape[0], Mx=p['X10'].shape[0])
Ed = Engine(c, p, 'double')
S = SpinZero(Ed, 1/7, bunch=16, exact=Ed)
inst = {"params":{"N_up":9,"N_dn":9,"rs":0.1}}
f = st.build(inst)
p2 = dict(p); p2['spin0'] = np.array(1/7)
L = c.L * rs if False else c.L * c.rs
rng = np.random.default_rng(4)
x = rng.uniform(size=(3, 36)) * L
print('engine spin', S.run(p, x, 0)[0])
print('jax spin   ', np.asarray(f(p2, x)[1]))
print('engine parent', Ed.run(p, x, 0)[0])
print('jax parent   ', np.asarray(f(p, x)[1]))
