"""Replay the combined endpoints without D4 reduction or complementary folding."""
import csv
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import LinearOperator, eigsh


def read(name):
    with Path(__file__).with_name(name).open() as f:
        return list(csv.DictReader(f))


def replay(src, record):
    N = int(src['L'])**2
    h = Fraction(src['h'])
    k = int(2*h)
    assert k == 2*h
    # Construct the original Pauli strings over plain bitstrings.
    sites = np.arange(N).reshape((int(src['L']), -1))
    bonds = [2**int(j)+2**int(i) for grid in (sites, sites.T)
             for row in grid for i, j in zip(row, row[1:])]
    spins = [2**i for i in range(N)]
    X = h >= 2
    z_terms = spins if X else bonds
    x_terms = bonds if X else spins
    words = np.arange(2**N)
    if X:
        words = np.array([i for i in words if int(i).bit_count() % 2 == 0])
    indices = np.full(2**N, -1)
    indices[words] = np.arange(len(words))
    cols = indices[words[:, None] ^ x_terms]
    assert cols.min() >= 0
    parity = np.array([(-1)**i.bit_count() for i in range(2**N)])
    zz = -(k if X else 2)*parity[words[:,None] & z_terms].sum(axis=1)
    hop = -(2 if X else k)
    m = len(words)
    B = csr_matrix((np.full(cols.size, float(hop)), cols.ravel(),
                    np.arange(0,cols.size+1,cols.shape[1])),shape=(m,m))
    B.setdiag(zz)
    # Mask the two aligned Z configurations, or just the X vacuum.
    keep = slice(1, None if X else -1)
    T = B[keep,keep]
    _, vec = eigsh(T, k=1, which="SA", tol=1e-12, v0=np.ones(T.shape[0]))
    v = abs(vec[:,0])
    for _ in range(120):
        v = 160*v-T@v
        v /= v.max()
    w = np.zeros(m)
    w[keep] = v
    lower = (int(src["even_hi"])+int(record["even_gap_lo"])*10**12)*2
    upper = (int(src["even_lo"])+int(record["even_gap_hi"])*10**12)*2

    def amplify(q):
        return np.array([int(float(x)*10**30) for x in q], dtype=object)

    def action(q):
        return zz.astype(object)*q + hop*q[cols].sum(axis=1)

    r = amplify(w)
    assert (r[keep] > 0).all()
    assert (action(r)[keep]*10**18 >= lower*r[keep]).all()
    # Raise odd levels only when proposing the two even vectors in Z.
    guess = B if X else LinearOperator(B.shape, matvec=lambda x: B@x + 100*(x-x[::-1]))
    _, vectors = eigsh(guess,k=2,which="SA",v0=np.ones(m),tol=1e-12)
    if not X:
        vectors += vectors[::-1].copy()
    a,b = map(amplify, vectors.T)
    if not X:
        assert np.array_equal(a,a[::-1]) and np.array_equal(b,b[::-1])
    da,db = [upper*q-10**18*action(q) for q in (a,b)]
    assert a@da > 0 and (a@da)*(b@db) > (a@db)**2
    print(N, h, T.shape[0], 'pass')


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError('Assertions must be active')
    old = read("intervals.csv")
    new = read("even_gap.csv")
    assert len(old) == len(new) == 5
    for src, record in zip(old, new):
        assert all(src[k] == record[k] for k in ('L','h'))
        replay(src, record)
