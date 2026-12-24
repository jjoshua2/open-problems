"""Test of the operator algebra on 16 sites, where the ground state is known exactly.

Its moments must satisfy everything the relaxation assumes: energy, stationarity, positive blocks.
It also checks that the maps between moments and blocks are adjoint, and the bound used for four pairs.

    python3 check_exact.py square 1/2 ; python3 check_exact.py strip 0
"""
import itertools
import sys
import relax                      # sets the number of threads before numpy is loaded
import numpy as np
from scipy.sparse.linalg import LinearOperator, eigsh
import certify
from certify import problem
from reduce import restore

P = problem(sys.argv[1], "4x4", sys.argv[2])
restore(P, np.zeros(P.B.shape[0]))      # the full problem, not the reduced one
N = 16
states = np.array([s for s in range(1 << N) if s.bit_count() == N // 2])
swap = {}
for a, b in itertools.combinations(range(N), 2):
    differ = ((states >> a) ^ (states >> b)) & 1
    swap[a, b] = np.searchsorted(states, np.where(differ, states ^ (1 << a | 1 << b), states))


def dot(v, p):
    """sigma_a . sigma_b applied to v."""
    return 2 * v[swap[p]] - v


def hamiltonian(v):
    v = v.ravel()
    return sum(j / P.unit / 4 * dot(v, (a, b)) for a, b, j in P.int_bonds.tolist())


w, v = eigsh(LinearOperator((len(states),) * 2, matvec=hamiltonian, dtype=float), k=2, which="SA", tol=1e-12)
assert w[1] - w[0] > 1e-6, "the ground state must be unique for this test"
g = v[:, 0]


def matchings(s):
    if not s:
        yield ()
    for i in range(1, len(s)):
        for rest in matchings(s[1:i] + s[i + 1:]):
            yield ((s[0], s[i]),) + rest


def loops(a, b):
    link = {}
    for x, y in a + b:
        link.setdefault(x, []).append(y)
        link.setdefault(y, []).append(x)
    left, count = set(link), 0
    while left:
        count, stack = count + 1, [left.pop()]
        while stack:
            for z in link[stack.pop()]:
                if z in left:
                    left.discard(z)
                    stack.append(z)
    return count


# Means of products of up to four commuting D_ab, from the states D_ab D_cd |g>.
doubles = [()] + [(p,) for p in swap] + [m for s in itertools.combinations(range(N), 4) for m in matchings(s)]
where = {m: i for i, m in enumerate(doubles)}
rows = np.empty((len(doubles), len(g)))
for i, m in enumerate(doubles):
    rows[i] = g if not m else dot(rows[where[m[1:]]], m[0])
table = rows @ rows.T
del rows
shapes, inverse = {}, {}
for k in range(5):
    shapes[k] = list(matchings(tuple(range(2 * k))))
    gram = np.array([[3.0**loops(a, b) for b in shapes[k]] for a in shapes[k]])
    inverse[k] = np.linalg.pinv(gram, rcond=1e-10)
least = min(x for x in np.linalg.eigvalsh(gram) if x > 1e-6)
print(f"four pairs: least nonzero eigenvalue {least:.6f}, largest coefficient {105**.5 * 81 / least:.3f} < 28")
assert 105**.5 * 81 / least < 28

cache, y = {}, np.zeros(len(P.keys))
for i, key in enumerate(P.keys):
    key, pairs = int(key), []
    while key:
        pairs.append((key >> 8 & 255, key & 255))
        key >>= 16
    k, sites = len(pairs), tuple(sorted(s for p in pairs for s in p))
    if sites not in cache:
        named = [tuple((sites[a], sites[b]) for a, b in m) for m in shapes[k]]
        cache[sites] = inverse[k] @ [table[where[m[:2]], where[m[2:]]] for m in named]
    y[i] = cache[sites][shapes[k].index(tuple(sorted(tuple(sorted(map(sites.index, p))) for p in pairs)))]

print(f"{len(P.keys)} moments, energy per site {w[0]/N:.12f}, from moments {P.c @ y:.12f}")
assert abs(P.c @ y - w[0] / N) < 1e-11
print(f"stationarity: {P.B.shape[0]} equations, largest violation {abs(P.B @ y).max():.1e}")
assert abs(P.B @ y).max() < 1e-9
G = P.blocks_of(y)
for b, Gb in zip(P.blocks, G):
    low = min(np.linalg.eigvalsh(x)[0] for x in Gb)
    print(f"{'ground-state' if b.kind else 'Gram'} block of {b.n} operators, sectors {b.size}: least eigenvalue {low:.1e}")
    assert low > -1e-10
assert (abs(y) <= P.most + 1e-10).all()

# The same state must fit the relaxation in which the products of distant operators are free numbers.
F = relax.Relaxation(relax.tables(certify.cell(sys.argv[1], "4x4"), **{**certify.CHOICE[sys.argv[1]], "link": 1}, log=lambda *a, **k: None),
                     (1, sys.argv[2]))
G2 = F.blocks_of(y[np.searchsorted(P.keys, F.keys)], F.mean_free(F.sums(G)))
miss = max(abs(a - b).max() for x, z in zip(G, G2) for a, b in zip(x, z))
print(f"{sum(int(b.free.sum()) for b in F.blocks)} free entries, {len(F.keys)} moments left, largest difference {miss:.1e}")
assert miss < 1e-10

rng = np.random.default_rng(1)
y = rng.normal(size=len(y))
X = [[(lambda a: a + a.T)(rng.normal(size=x.shape)) for x in Gb] for Gb in G]
one = sum((g * x).sum() * s for wt, Gb, Xb in zip(P.weights, P.blocks_of(y), X) for g, x, s in zip(Gb, Xb, wt))
assert abs(one - P.moments_of(X) @ y) < 1e-9 * abs(one)
print("maps are adjoint; all passed")
