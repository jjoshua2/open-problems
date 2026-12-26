"""Expand an SU(2) state of dmrg.py into the verifier's MPS file. usage: export.py INSTANCE_ID OUTDIR TAG OUT.h5"""
import sys, json, os, time, numpy as np, h5py
iid, out, tag, dst = sys.argv[1:5]; src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'hubbard_dmrg.py')).read()
sys.argv = ['dmrg.py', iid, out, '1', 'col']; exec(src.split("done = sorted(")[0])       # the same driver, order and operator
from pyblock2.algebra.io import MPSTools
t0 = time.time()
ket = d.load_mps(tag=tag, nroots=1); ket = d.copy_mps(ket, tag='X'+tag)
if ket.dot != 1: ket = d.adjust_mps(ket, dot=1)[0]
D = int(tag[1:])                                             # one-site sweeps: the two-site state loses a little when it is split
if not os.environ.get('NOSWEEP'): print('one-site sweeps', d.dmrg(mpo, ket, n_sweeps=4, bond_dims=[D]*4, noises=[0]*4, thrds=[1e-9]*4, iprint=0, tol=1e-7), f'{time.time()-t0:.0f}s', flush=True)
imp = d.get_identity_mpo(); E = d.expectation(ket, mpo, ket) / d.expectation(ket, imp, ket); print('block2 energy', repr(float(E)), E/n, flush=True)
z = d.mps_change_to_sz(ket, 'Z'+tag); P = MPSTools.from_block2(z); print('expanded', f'{time.time()-t0:.0f}s', flush=True)
q = lambda l: (int(l.n), int(l.twos)); S = {(0, 0): 0, (1, 1): 1, (1, -1): 2, (2, 0): 3}
tmp = dst + '.tmp'; left = {(0, 0): (0, 1)}; dims = []
with h5py.File(tmp, 'w') as h:
    h.attrs.update(format='qmbl-mps', format_version=1, local_basis='electron', n_sites=n, instance_id=iid, energy=float(E), producer='block2 (SU(2) DMRG), expanded to S^z')
    h['site_order'] = np.asarray(order, np.int64); g = h.create_group('tensors')
    for i, t in enumerate(P.tensors):
        B = []
        for x in t.blocks:
            a = np.asarray(x.reduced); lab = [q(l) for l in x.q_labels]
            if i == 0 and a.ndim == 2: lab, a = [(0, 0)] + lab, a[None]
            elif i == n-1 and a.ndim == 2: a = a[..., None]
            s = S[lab[1]]; l = lab[0]; r = (l[0]+(0, 1, 1, 2)[s], l[1]+(0, 1, -1, 0)[s]); B.append((l, s, r, a[:, 0, :]))
        right, o = {}, 0
        for r, c in sorted({(r, a.shape[1]) for l, s, r, a in B}): right[r] = (o, c); o += c
        cl = sum(c for _, c in left.values()); A = np.zeros((cl, 4, o))
        for l, s, r, a in B:
            if l not in left: continue
            (u, cu), (v, cv) = left[l], right[r]; assert a.shape == (cu, cv); A[u:u+cu, s, v:v+cv] = a
        g.create_dataset(str(i), data=A, chunks=(min(256, A.shape[0]), 1, min(256, A.shape[2])), compression='gzip', compression_opts=4, shuffle=True)
        dims.append(o); left = right
os.replace(tmp, dst); print(dst, f'{os.path.getsize(dst)/1e6:.0f} MB, largest bond {max(dims)}, {time.time()-t0:.0f}s', flush=True)
