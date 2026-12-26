import os, sys, importlib.util
os.environ.setdefault('OMP_NUM_THREADS','1')
sys.path.insert(0, '/workspace/x_heg2d_dense/src/qmbl-heg2d-pair-motion/train')
sys.path.insert(0, '/workspace/x_dense_3d_14_38/verifier1143')
import numpy as np, jax, jax.numpy as jnp
from model import make_cfg
from engine import Engine, SpinZero
from qrec_verify import continuum as CT

def load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m
st = load('/workspace/x_heg2d_dense/src/qmbl-heg2d-pair-motion/state.py', 'st')
p = {k: np.asarray(v, float) for k, v in np.load('/workspace/x_heg2d_dense/src/research/dense-2d-gas/pair-motion/params/18b0.1.npz').items()}
nl = sum(k.startswith('ws') for k in p)
c = make_cfg(nup=9, ndn=9, rs=0.1, K=p['u'].shape[1], npw=p['pw'].shape[0], H=p['b0'].size, layers=nl,
             As=p['ws0'].shape[2], Av=p['wv0'].shape[2], At=p['wt0'].shape[2], Mv=p['P0'].shape[0], Mt=p['Pt0'].shape[0], Mx=p['X10'].shape[0])
Ed = Engine(c, p, 'double')
S = SpinZero(Ed, 1/7, bunch=8, exact=Ed)
inst = {"params":{"N_up":9,"N_dn":9,"rs":0.1}}
f = st.build(inst)
p2 = dict(p); p2['spin0'] = np.array(1/7.0)
L = c.L * c.rs
rng = np.random.default_rng(5)
x = rng.uniform(size=(2, 36)) * L
print('engine parent E/n', Ed.energy(p, x)[0]/18)
print('engine spin E/n', S.energy(p, x)[0]/18)

# finite difference laplacian of log|psi| is messy near nodes. Use jax grad of log.
def logabs(params, y):
    s, l = f(params, y[None, :])
    return l[0]

def kin(params, y):
    g = jax.grad(lambda z: logabs(params, z))(y)
    h = jax.hessian(lambda z: logabs(params, z))(y)
    lap = jnp.trace(h) + jnp.sum(g*g)
    return -0.5 * lap

for i in range(2):
    kp = float(kin(p, jnp.asarray(x[i])))
    ks = float(kin(p2, jnp.asarray(x[i])))
    print(i, 'jax kin parent', kp, 'spin', ks)
print('engine kinetic parent', (Ed.energy(p, x)[3]+Ed.energy(p, x)[4]))
