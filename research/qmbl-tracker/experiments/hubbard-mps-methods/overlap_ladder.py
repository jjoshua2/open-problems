"""Overlap spectrum of exported Hubbard 3x4 states vs exact eigenbasis, across chi.
python overlap_ladder.py spec_chi8.h5 [spec_chi16.h5 ...]
Measures where the residual contamination weight lives in excitation energy as chi grows."""
import sys, itertools
import numpy as np, h5py
Lx, Ly, n = 3, 4, 5; N = 12
st = [c for c in itertools.combinations(range(N), n)]; m = len(st)
d = np.load('/tmp/mv/hub_ed.npz'); w = d['w']; V = d['V']
# exact ground energy for gap: E0 for n5+5 U8 3x4 — compute from lowest eigenvalue w[0]
E0 = None
print('note: w[] are the lowest 24 eigenvalues; gaps relative to w[0]')
for path in sys.argv[1:]:
    f = h5py.File(path, 'r')
    order = list(f['site_order'][:]); ns = f.attrs['n_sites']
    T = [f['tensors'][str(i)][:] for i in range(ns)]
    v = T[0]
    for i in range(1, ns): v = np.tensordot(v, T[i], axes=([-1],[0]))
    v = v.reshape([4]*ns)
    v = v/np.sqrt(np.sum(v**2))
    A = np.zeros((m, m))
    for iu, u in enumerate(st):
        us = set(u)
        for idd, dd in enumerate(st):
            ds = set(dd)
            es = [(1 if s in us else 0)+2*(1 if s in ds else 0) for s in range(N)]
            idx = [es[order[p]] for p in range(ns)]
            a = v[tuple(idx)]
            if a == 0: continue
            cnt = sum(1 for i in us for j in ds if i > j)
            if cnt % 2: a = -a
            A[iu, idd] = a
    cs = np.array([(V[:,k].reshape(m,m)*A).sum() for k in range(V.shape[1])])
    wgt = cs**2
    print(f'\n=== {path}: ground overlap |c0|^2 = {wgt[0]:.6f}, contamination x = {1-wgt[0]:.5f}')
    print(' n   eps_n     w_n        w*eps')
    for k in range(1, 24):
        if wgt[k] > 1e-9:
            print(f"{k:2d}  {w[k]-w[0]:7.4f}  {wgt[k]:.3e}   {(wgt[k]*(w[k]-w[0])):+.3e}")
    lo24 = wgt[1:24].sum()
    print(f'weight in first-24 excitations: {lo24:.3e} of {1-wgt[0]:.3e} total contamination')
