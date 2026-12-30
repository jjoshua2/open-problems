"""Post-primary diagnostic. One interpolation rule for all lengths and spacings."""
import json
import sys
import time

import numpy as np
import scipy.linalg as la
from pyscf import fci

from transfer import NE, integrals, jobs, product, setup, translated


def rotation(m, D, U, ci, info, mode):
    assert mode == 'weighted'
    p = float(ci[0, 0]**2)
    assert 0. < p < 1.
    # Rotate through fraction p of each principal angle, preserving the CI coefficients.
    V = la.fractional_matrix_power(U, p)
    assert np.max(abs(V.imag)) < 1.e-10
    V = V.real.copy()
    assert np.max(abs(V.T @ V - np.eye(len(V)))) < 1.e-9
    return V


def evaluate(n, r, b):
    t = time.process_time()
    m, D, U, ci, info = setup(n, r, b)
    V = rotation(m, D, U, ci, info, 'weighted')
    d, g = fci.direct_spin1.make_rdm12(ci, 10, NE)
    h, v = integrals(m, D, translated(m))
    v = np.einsum('pqrs,pi,qj,rk,sl->ijkl', v, V, V, V, V, optimize=True)
    e = product(V.T @ h @ V, v, m.energy_nuc(), d, g)
    print(json.dumps(dict(instance=info['instance'], donor=info['donor'],
                          weight=ci[0, 0]**2, weighted=e, cpu=time.process_time()-t),
                     allow_nan=False))


if __name__ == '__main__':
    j = int(sys.argv[1]), float(sys.argv[2]), sys.argv[3]
    assert j in jobs()
    evaluate(*j)
