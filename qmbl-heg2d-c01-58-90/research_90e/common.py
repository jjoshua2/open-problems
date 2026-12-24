import os
os.environ.setdefault('JAX_ENABLE_X64', '1')
import sys, json, importlib.util
import numpy as np
import jax
jax.config.update('jax_enable_x64', True)
import jax.numpy as jnp
sys.path.insert(0, '/workspace/hubbard/verifier')
from qrec_verify import continuum as C

SRC = '/workspace/c01_58_90/src'

def load_module(path, name):
    d = os.path.dirname(path)
    if d not in sys.path: sys.path.insert(0, d)
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    return m

BASE = {
 58: dict(state=SRC + '/qmbl-heg2d-classic-transfer/square_58_P_29_29_30/state.py',
          params=SRC + '/qmbl-heg2d-classic-transfer/square_58_P_29_29_30/params.npz',
          inst='/workspace/hubbard/qmbl/data/HEG2D/square_58_P_29_29_30.json'),
 90: dict(state=SRC + '/research/heg2d-ladder/submission-90b30/state.py',
          params=SRC + '/research/heg2d-ladder/submission-90b30/params.npz',
          inst='/workspace/hubbard/qmbl/data/HEG2D/square_90_P_45_45_30.json'),
}

def baseline(n):
    b = BASE[n]
    inst = json.load(open(b['inst']))
    mod = load_module(b['state'], f'base{n}')
    fn = mod.build(inst)
    params = dict(np.load(b['params']))
    cell = C.cell_from_instance(inst)
    ew = C.Ewald.build(cell.A)
    def logabs(x):
        s, l = fn(params, x[None])
        return l[0], s[0]
    return logabs, cell, ew, fn, params
