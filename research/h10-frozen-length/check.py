"""Separate contraction by applying an effective Hamiltonian to the saved CI vector."""
import json
import sys
import time

import numpy as np
from pyscf import fci, scf

from transfer import NE, jobs, setup, translated, integrals


def check(n, r, b, full=False, mode="aligned"):
    start = time.process_time()
    m, D, U, ci, info = setup(n, r, b)
    if mode == 'direct':
        U = np.eye(n)
    elif mode != 'aligned':
        from weight import rotation
        U = rotation(m, D, U, ci, info, mode)
    ao = m.intor('int2e', aosym='s8') if full else translated(m)
    h, v = integrals(m, D @ U, ao)
    del ao
    # Equivalent tiles carry identical CI vectors. Sum local operators first,
    # putting half of each cross-tile potential in each endpoint's Hamiltonian.
    a = np.zeros((10, 10))
    w = np.zeros((10,)*4)
    d = fci.direct_spin1.make_rdm1(ci, 10, NE)
    blocks = [slice(i, i+10) for i in range(0, n, 10)]
    for i in blocks:
        a += h[i, i]
        w += v[i, i, i, i]
        for j in blocks:
            if i != j:
                a += .5*np.einsum('pqrs,rs->pq', v[i, i, j, j], d)
                a -= .25*np.einsum('prsq,rs->pq', v[i, j, j, i], d)
    e = (m.energy_nuc() + fci.direct_spin1.energy(a, w, ci, 10, NE))/n
    idx = np.arange(n) % 10 < 5
    P = np.diag(2.*idx)
    J, K = scf.hf.dot_eri_dm(v, P)
    edet = (m.energy_nuc() + (P*(h + .5*J - .25*K)).sum())/n
    rows = {x['instance']: x for x in map(json.loads, open('predictions.jsonl'))}
    ref = rows[info['instance']]
    if mode not in ('direct', 'aligned'):
        ref = next(x for x in map(json.loads, open('weighted.jsonl')) if x['instance']==info['instance'])
    result = dict(instance=info['instance'], full_ao=full, mode=mode, energy=e,
                  err=e-ref[mode], cpu=time.process_time()-start)
    if mode == 'aligned':
        result.update(det=edet, det_err=edet-ref['det'])
    print(json.dumps(result, allow_nan=False), flush=True)
    assert max(abs(result['err']), abs(result.get('det_err', 0))) < 1.e-9


if __name__ == '__main__':
    j = int(sys.argv[1]), float(sys.argv[2]), sys.argv[3]
    assert j in jobs()
    check(*j, full='--full' in sys.argv, mode=sys.argv[4] if len(sys.argv)>4 and not sys.argv[4].startswith('-') else 'aligned')
