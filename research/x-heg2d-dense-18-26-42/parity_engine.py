import os, sys, importlib.util
os.environ.setdefault('OMP_NUM_THREADS','1')
sys.path.insert(0, '/workspace/x_heg2d_dense/src/qmbl-heg2d-pair-motion/train')
import numpy as np, jax, jax.numpy as jnp
from model import make_cfg
from engine import Engine

def load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m
st = load('/workspace/x_heg2d_dense/src/qmbl-heg2d-pair-motion/state.py', 'st')
p = {k: np.asarray(v, float) for k, v in np.load('/workspace/x_heg2d_dense/src/research/dense-2d-gas/pair-motion/params/18b0.1.npz').items()}
nl = sum(k.startswith('ws') for k in p)
c = make_cfg(nup=9, ndn=9, rs=0.1, K=p['u'].shape[1], npw=p['pw'].shape[0], H=p['b0'].size, layers=nl,
             As=p['ws0'].shape[2], Av=p['wv0'].shape[2], At=p['wt0'].shape[2], Mv=p['P0'].shape[0], Mt=p['Pt0'].shape[0], Mx=p['X10'].shape[0])
print('cfg', c)
E = Engine(c, p, 'double')
inst = {"params":{"N_up":9,"N_dn":9,"rs":0.1,"twist":"Gamma"}, "n_sites":18, "lattice":"square", "boundary":"P"}
f = st.build(inst)
L = c.L * c.rs
print('L', L, 'c.L', c.L)
rng = np.random.default_rng(3)
x = rng.uniform(size=(6, 36)) * L
le = E.run(p, x, 0)
sj, lj = f(p, x)
print('engine log', le[0])
print('jax log   ', np.asarray(lj))
print('sign eng', le[1], 'jax', np.asarray(sj))
print('max dlog', np.max(np.abs(le[0]-np.asarray(lj))))
