#!/usr/bin/env python3
"""Write a z2ising.py state in the verifier's format (Hadamard on every site: exact) and contract it with the verifier's code.
  python export_z2.py RUNDIR INSTANCE_JSON OUT.h5 [--bits B]     B mantissa bits kept (default 24: single precision, as stored)
The two halves of each tensor differ only in signs, so gzip with this chunk shape stores the numbers once."""
import argparse, json, os, sys, time
ap = argparse.ArgumentParser(); ap.add_argument('run'); ap.add_argument('inst'); ap.add_argument('out'); ap.add_argument('--bits', type=int, default=24); ap.add_argument('--loss', type=float, default=0, help='instead of --bits: infidelity allowed per site; rows are rounded according to their weight in the state')
a = ap.parse_args()
V = os.environ.get('QMBL_VERIFIER', '/home/claude/w/verifier'); sys.path[:0] = [V, V + '/adapters']
import numpy as np, h5py
from mps_numpy import snake_order
from qrec_verify import mps as Q
inst = json.load(open(a.inst)); n = inst['n_sites']; L = int(round(n ** .5)); assert L * L == n and inst['boundary'] == 'O'
meta = json.load(open(a.run + '/meta.json')); assert meta['L'] == L and abs(meta['h'] - inst['params']['h']) < 1e-12
z = np.load(a.run + '/state.npz'); d = z['d']
def rnd(x):
    m, e = np.frexp(x); s = 2. ** a.bits; return np.ldexp(np.round(m * s) / s, e)
def leftweights():          # diagonal of the left density matrix on every bond (the stored tensors are right isometries)
    A = [z[f'A{k}'].astype(np.float64) for k in range(n)]; r = [np.eye(d[0][0]), np.eye(d[0][1])]; out = []
    for k in range(n):
        out.append(np.maximum(np.concatenate([np.diag(x) for x in r]), 1e-14)); a0, c0 = d[k][0], d[k + 1][0]; c = [slice(0, c0), slice(c0, None)]; b = [slice(0, a0), slice(a0, None)]
        r = [sum(A[k][b[p], c[q]].T @ (r[p] @ A[k][b[p], c[q]]) for p in (0, 1)) for q in (0, 1)]
        t = np.trace(r[0]) + np.trace(r[1]); r = [x / t for x in r]
    return out
w = leftweights() if a.loss else None
def rows(x, k):
    st = np.exp2(np.floor(np.log2(np.sqrt(12 * a.loss / x.size / w[k]))))[:, None]; st = np.minimum(st, 2. ** -6); return np.round(x / st) * st
tmp = a.out + '.tmp'
with h5py.File(tmp, 'w') as f:
    for k, v in dict(format='qmbl-mps', format_version=1, local_basis='spin-half', n_sites=n, instance_id=inst['instance_id'],
                     producer=f'z2ising.py: parity-conserving two-site DMRG, exact Hadamard rotation, chi {d.sum(1).max()}').items(): f.attrs[k] = v
    f['site_order'] = np.asarray(snake_order(L, L), dtype=np.int64); g = f.create_group('tensors')
    for k in range(n):
        A = z[f'A{k}'].astype(np.float64); A = rows(A, k) if a.loss else rnd(A); a0, c0 = d[k][0], d[k + 1][0]
        s = np.ones_like(A); s[:a0, c0:] = -1; s[a0:, :c0] = -1
        T = np.stack([A, s * A], 1)
        g.create_dataset(str(k), data=T, compression='gzip', compression_opts=9 if a.loss else 4, shuffle=True, chunks=(min(4, T.shape[0]), 2, T.shape[2]))
mf = Q.load(tmp, inst); mpo = Q.build_mpo(inst, mf.order); t = time.time()
E = Q.contract(mf, mpo, layers=1)['value']
with h5py.File(tmp, 'a') as f: f.attrs['energy'] = float(E)
os.replace(tmp, a.out)
bar = min(r['energy'] for r in inst['rows'] if r.get('bound_type') == 'variational')
print(json.dumps(dict(instance=inst['instance_id'], chi=mf.chi_max, E_dmrg=meta['sweeps'][-1]['E'], E=E, per_site=E / n, bar=bar, margin_total=bar - E,
      margin_per_site=(bar - E) / n, contract_s=round(time.time() - t, 1), MB=round(os.path.getsize(a.out) / 1e6, 1), sha256=Q.file_sha256(a.out))))
