#!/usr/bin/env python3
"""Rotate a parity-basis state (ising_dmrg.py) to the verifier's basis and write the qmbl-mps file, one tensor at a time.
  python export_score.py RUNDIR INSTANCE_JSON OUT.h5 [--bits B] [--chi C]
--bits keeps B mantissa bits per number (0: all 52) so that the file compresses; the stated energy is then recomputed
from the rounded tensors by the verifier's own contraction code."""
import argparse, json, os, pickle, sys, time
ap = argparse.ArgumentParser(); ap.add_argument('run'); ap.add_argument('inst'); ap.add_argument('out')
ap.add_argument('--bits', type=int, default=0); ap.add_argument('--chi', type=int, default=0)
a = ap.parse_args()
V = os.environ.get('QMBL_VERIFIER', '/home/claude/w/verifier'); sys.path[:0] = [V, V + '/adapters']
import numpy as np, h5py
from mps_numpy import snake_order
from qrec_verify import mps as Q
inst = json.load(open(a.inst)); n = inst['n_sites']; L = int(round(n ** .5)); assert L * L == n
meta = json.load(open(a.run + '/meta.json')); assert meta['L'] == L and abs(meta['h'] - inst['params']['h']) < 1e-12
psi = pickle.load(open(a.run + '/state.pkl', 'rb'))
if a.chi: psi.compress_svd({'chi_max': a.chi, 'svd_min': 1e-12})
def rnd(x):
    if not a.bits: return x
    m, e = np.frexp(x); s = 2. ** a.bits
    return np.ldexp(np.round(m * s) / s, e)
tmp = a.out + '.tmp'
with h5py.File(tmp, 'w') as f:
    for k, v in dict(format='qmbl-mps', format_version=1, local_basis='spin-half', n_sites=n, instance_id=inst['instance_id'],
                     producer=f'TeNPy parity-conserving two-site DMRG, exact Hadamard rotation, chi {max(psi.chi)}').items(): f.attrs[k] = v
    f['site_order'] = np.asarray(snake_order(L, L), dtype=np.int64)
    g = f.create_group('tensors')
    for k in range(n):
        site = psi.sites[k]; p = [site.state_labels[s] for s in ('up', 'down')]
        B = psi.get_B(k, form='Th' if k == 0 else 'B').transpose(['vL', 'p', 'vR']).to_ndarray()[:, p, :]
        A = np.stack([B[:, 0] + B[:, 1], B[:, 0] - B[:, 1]], 1) / 2 ** .5
        g.create_dataset(str(k), data=rnd(A), compression='gzip', compression_opts=4, shuffle=True)
mf = Q.load(tmp, inst); mpo = Q.build_mpo(inst, mf.order); t = time.time()
E = Q.contract(mf, mpo, layers=1)['value']
with h5py.File(tmp, 'a') as f: f.attrs['energy'] = float(E)
os.replace(tmp, a.out)
bar = min(r['energy'] for r in inst['rows'] if r.get('bound_type') == 'variational')
print(json.dumps(dict(instance=inst['instance_id'], chi=mf.chi_max, E_dmrg=meta['sweeps'][-1]['E'], E=E, per_site=E / n, bar=bar,
                      margin_total=bar - E, margin_per_site=(bar - E) / n, contract_s=round(time.time() - t, 1), MB=round(os.path.getsize(a.out) / 1e6, 1))))
