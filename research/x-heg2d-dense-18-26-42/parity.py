import importlib.util, json, numpy as np, sys
import jax

def load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m

dense = load('/workspace/x_heg2d_dense/src/research/dense-2d-gas/pair-motion/state.py', 'dense')
new = load('/workspace/x_heg2d_dense/src/qmbl-heg2d-pair-motion/state.py', 'new')
inst = {"model":"HEG2D","lattice":"square","n_sites":18,"boundary":"P","params":{"N_up":9,"N_dn":9,"rs":0.1,"twist":"Gamma"},"instance_id":"HEG2D/square_18_P_9_9_0.1"}
p = dict(np.load('/workspace/x_heg2d_dense/src/research/dense-2d-gas/pair-motion/params/18b0.1.npz'))
rng = np.random.default_rng(1)
L = np.sqrt(np.pi*18)*0.1
x = rng.uniform(0, L, size=(4, 36))
fd = dense.build(inst)
fn = new.build(inst)
a = fd(p, x)
b = fn(p, x)
print('dense', np.asarray(a[0]), np.asarray(a[1]))
print('new  ', np.asarray(b[0]), np.asarray(b[1]))
print('max dlog', float(np.max(np.abs(np.asarray(a[1])-np.asarray(b[1])))))
p2 = dict(p); p2['spin0'] = np.array(1/7)
c = fn(p2, x)
print('spin0', np.asarray(c[0]), np.asarray(c[1]))
print('spin0 shift', np.asarray(c[1])-np.asarray(b[1]))
