"""Exact even TFIsing gap inequalities. NumPy and SciPy only propose vectors."""
import csv
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import eigsh


UNIT = 10**18
SCALE = 10**6


def rotations(L, rotated):
    """Proposal cache. In Z, fold global inversion in addition to D4."""
    n = L * L
    words = np.arange(2**n)
    weight = np.array([s.bit_count() for s in range(2**n)])
    if rotated:
        words = words[weight % 2 == 0]
    canonical = words.copy()
    grid = np.arange(n).reshape(L, L)
    for flip in (grid, grid.T):
        for k in range(4):
            perm = np.rot90(flip, k).ravel()
            val = (((words[:, None] >> perm) & 1) << np.arange(n)).sum(axis=1)
            if not rotated:
                val = np.minimum(val, 2**n - 1 - val)
            canonical = np.minimum(canonical, val)
    reps, index, size = np.unique(canonical, return_inverse=True, return_counts=True)
    ids = np.full(2**n, -1)
    ids[words] = index
    bonds = np.array([(1 << i) | (1 << j) for i in range(n) for j in range(i+1,n)
                      if j-i == L or (j-i == 1 and j % L)])
    moves = bonds if rotated else (1 << np.arange(n))
    row = np.repeat(np.arange(len(reps)), len(moves))
    col = ids[(reps[:, None] ^ moves).ravel()]
    adj = coo_matrix((np.sqrt(size[row]/size[col]), (row, col)),
                     shape=(len(reps), len(reps))).tocsr()
    diagonal = (2*weight[reps] - n if rotated else
                (2*(weight[reps[:, None] & bonds] % 2) - 1).sum(axis=1))
    return ids, size, adj, diagonal


def propose(data, h2, rotated):
    ids, size, adj, diagonal = data
    H2 = (h2 if rotated else 2) * diags(diagonal, dtype=float) - (2 if rotated else h2) * adj
    # H2 = 2H. Keep any orbit-internal transitions, including self loops.
    def solve(A, k):
        return eigsh(A, k=k, which="SA", v0=np.ones(A.shape[0]), tol=1e-13)

    _, vec = solve(H2, 2)
    _, trial = solve(H2[1:, 1:], 1)
    # Smooth the tiny entries of the strictly positive trial.
    v = np.abs(trial[:, 0])
    M = H2[1:, 1:]
    shift = max(M.diagonal())
    for _ in range(100):
        v = shift*v - M@v
        v /= max(v)
    return ids, [list(map(int, np.rint(1e28 * a / np.sqrt(size))))
                 for a in (np.r_[0, v], vec[:, 0], vec[:, 1])]


def certify(L, h2, rotated, proposal, e0lo, e0hi):
    """Rebuild all rows of 2H in the even sector using Python integers."""
    n = L**2
    ids, candidates = proposal
    mask = (1 << n)-1
    # Z-basis representatives have their high bit clear. Each vector entry
    # is an amplitude on a normalized complementary pair. In X keep even words.
    states = ([i for i in range(mask+1) if i.bit_count() % 2 == 0]
              if rotated else list(range(1 << (n-1))))
    assert len(states) == 1 << (n-1)
    idx = {s: i for i, s in enumerate(states)}
    assert all(ids[s] >= 0 for s in states)
    v, a, b = [[z[ids[s]] for s in states] for z in candidates]
    assert v[0] == 0 and min(v[1:]) > 0
    bonds = []
    for y in range(L):
        for x in range(L):
            i = y*L+x
            if x:
                bonds.append((1 << i) + (1 << (i-1)))
            if y:
                bonds.append((1 << i) + (1 << (i-L)))
    assert len(bonds) == 2*L*(L-1)
    steps = bonds if rotated else [1 << i for i in range(n)]
    hop = 2 if rotated else h2
    lower = None
    G = [0, 0, 0]
    K = [0, 0, 0]
    for i, s in enumerate(states):
        if rotated:
            diag = h2 * (2*s.bit_count()-n)
            js = [idx[s ^ t] for t in steps]
        else:
            diag = sum(2 if (s & t).bit_count() == 1 else -2 for t in bonds)
            js = [idx[min(s ^ t, mask ^ s ^ t)] for t in steps]
        def apply(z):
            return diag*z[i] - hop*sum(z[j] for j in js)
        if i:
            # v[0]=0 deletes the column. Floor each row after subtracting E0.
            val = (UNIT*apply(v) - 2*e0hi*v[i])*SCALE // (2*UNIT*v[i])
            lower = val if lower is None else min(lower, val)
        ha, hb = apply(a), apply(b)
        G[0] += a[i]*a[i]
        G[1] += a[i]*b[i]
        G[2] += b[i]*b[i]
        K[0] += a[i]*ha
        K[1] += a[i]*hb
        K[2] += b[i]*hb

    def positive(m):
        return m[0] > 0 and m[0]*m[2] > m[1]**2

    assert positive(G)
    # Find an outward-rounded Ritz upper by exact 2x2 determinant checks.
    def upper_ok(u):
        return positive([2*(SCALE*e0lo+UNIT*u)*g - SCALE*UNIT*k
                         for g, k in zip(G, K)])

    lo, hi = 0, 100*SCALE
    assert upper_ok(hi) and not upper_ok(lo)
    while hi-lo > 1:
        mid = (hi+lo)//2
        if upper_ok(mid):
            hi = mid
        else:
            lo = mid
    assert 0 < lower < hi
    return lower, hi


def main():
    if not __debug__:
        raise RuntimeError("Assertions must be active")
    with Path(__file__).with_name("intervals.csv").open() as f:
        rows = list(csv.DictReader(f))
    keys = [(int(r["L"]), 2*Fraction(r["h"])) for r in rows]
    assert keys == [(3,1), (4,2), (4,4), (4,6), (4,7)]
    bounds = []
    output = csv.writer(sys.stdout, lineterminator="\n")
    output.writerow(["L","h","cat_lo","vacuum_lo","even_gap_lo","even_gap_hi"])
    for L in (3, 4):
        data = [rotations(L, rot) for rot in (False, True)]
        for row, (side, twice) in zip(rows, keys):
            if side != L:
                continue
            h2 = int(twice)
            e0lo, e0hi = int(row["even_lo"]), int(row["even_hi"])
            assert e0lo < e0hi <= e0lo+2
            trials = [certify(L, h2, rot, propose(data[rot], h2, rot), e0lo, e0hi)
                      for rot in (False, True)]
            lo, hi = max(t[0] for t in trials), min(t[1] for t in trials)
            assert lo*UNIT > int(row["gap_hi"])*SCALE and lo < hi
            output.writerow([L, row["h"], trials[0][0], trials[1][0], lo, hi])
            bounds.append((lo,hi))
    assert bounds[1][0] > bounds[2][1]
    assert bounds[2][1] < bounds[3][0] and bounds[3][1] < bounds[4][0]


if __name__ == "__main__":
    main()
