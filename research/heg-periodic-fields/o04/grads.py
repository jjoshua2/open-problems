"""Recompute log|psi| gradients (and laplacian) of saved configurations with the native evaluators."""
import env
from pathlib import Path
import numpy as np
import cell128 as c
from cell128 import *

def gradients(key):
    bankdir = Path('o04/banks'); out = Path('o04/data')
    y = np.load(bankdir / ('race' + key + '.npy'))
    n = (y.shape[-1] - 7) // 2
    if key.startswith('L'):
        nm = key[1:]; base, j = nm.split('_'); name = base.rstrip('0123456789'); r = int(base[len(name):])
        rec = json.loads((out / (key + '.json')).read_text()); p = rec['history'][-1]['p']
        m = Cell128(name, r, int(j)); lib = libL
    else:
        name = key.rstrip('0123456789'); r = int(key[len(name):])
        rec = json.loads((out / (key + '.json')).read_text()); p = rec['history'][-1]['p']
        m = Cell(name, r); lib = ct.CDLL('./competition/tri.so'); lib.fermion.argtypes = fn.argtypes; lib.fermion.restype = None
    p = np.ascontiguousarray(p, float); site = np.ascontiguousarray(m.sites)
    x = np.ascontiguousarray(y[:, :, 7:].reshape(-1, 2 * n))
    G = np.empty((len(x), 2 * n)); L = np.empty(len(x)); LG = np.empty(len(x))
    for s in range(0, len(x), 2000):
        xx = x[s:s + 2000]; z = np.empty((len(xx), 2 * n + 3))
        lib.fermion(2, n, float(r), p.ctypes.data, site.ctypes.data, 0, len(xx), 0, 0, 0, .1, xx.ctypes.data, z.ctypes.data, None)
        assert np.isfinite(z).all()
        assert np.abs(z[:, 0] - y[:, :, 0].reshape(-1)[s:s + 2000]).max() < 1e-6
        G[s:s + 2000] = z[:, 3:]; L[s:s + 2000] = z[:, 1]; LG[s:s + 2000] = z[:, 2]
    return y, G.reshape(*y.shape[:2], n, 2), n, r
