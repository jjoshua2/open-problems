#!/usr/bin/env python3
"""Parameter file for fstate.cpp from a state file: python tofst.py STATE.npz OUT.fst"""
import sys, numpy as np, vmcc
z = np.load(sys.argv[1]); L, K = int(z['L']), int(z['K']); per = 'per' in z and bool(z['per']); g = vmcc.Geo(L, K, 10 ** 6, per=per); p = {k: v.astype(np.float64) for k, v in vmcc.params(z, g).items()}
N = L * L; NP = (N + 15) // 16 * 16; W = p['W'].reshape(K, K, 16); pat = np.arange(1 << K); s = 2. * (pat[:, None] >> np.arange(K) & 1) - 1
T = np.stack([s @ W[k] for k in range(K)])                                 # sites outside an open lattice read as -1; C takes that back
C = np.where(g.nbr < N, 0, 1.) @ p['W'] ; J = np.zeros((N, NP)); J[:, :N] = np.triu(p['J'][g.pair], 1)
with open(sys.argv[2], 'wb') as f:
    np.array([L, K, per, 16], np.int32).tofile(f)
    for a in (T, C, J, p['B'], p['b'][g.site], p['a'], p['c'], p['m'][g.site], p['d']): np.ascontiguousarray(a, np.float32).tofile(f)
