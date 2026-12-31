"""Test of the operator algebra on 16 sites, where the ground state is known exactly.

Its moments must satisfy everything the relaxation assumes: energy, stationarity, positive blocks.
It also checks that the maps between moments and blocks are adjoint, and the bound used for four pairs.

The test uses the original problem of relax.py, on which proof.py works, and then checks that the shorter
problem of reduce.py gives the same matrices.

    python3 check_exact.py square 1/2 ; python3 check_exact.py square 3/5
"""
import sys
from fractions import Fraction
import relax
import solve
import numpy as np
from scipy.sparse.linalg import LinearOperator, eigsh
import certify
from reduce import reduce

kind, value = sys.argv[1], Fraction(sys.argv[2])
P = relax.Relaxation(certify.tables(kind, 4), (Fraction(1), value))
N = 16
states = np.arange(1 << N)


def dot(v, a, b):
    """sigma_a . sigma_b applied to v."""
    differ = ((states >> a) ^ (states >> b)) & 1
    return 2 * v[np.where(differ, states ^ (1 << a | 1 << b), states)] - v


def pauli(v, s, axis):
    sign = 1 - 2 * ((states >> s) & 1)
    if axis == 3:
        return v * sign
    return v[states ^ (1 << s)] if axis == 1 else (1j * sign * v)[states ^ (1 << s)]


def hamiltonian(v):
    v = v.ravel()
    return sum(j / P.unit / 4 * dot(v, a, b) for a, b, j in P.int_bonds)


w, v = eigsh(LinearOperator((1 << N,) * 2, matvec=hamiltonian, dtype=float), k=2, which="SA", tol=1e-12)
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


eight = list(matchings(tuple(range(8))))
gram = np.array([[3.0**loops(a, b) for b in eight] for a in eight])
least = min(x for x in np.linalg.eigvalsh(gram) if x > 1e-6)
print(f"four pairs: least nonzero eigenvalue {least:.6f}, largest coefficient {105**.5 * 81 / least:.3f} < 28")
assert 105**.5 * 81 / least < 28
inverse, cache = np.linalg.pinv(gram, rcond=1e-10), {}


def product(m):
    """The product of sigma_a . sigma_b over a matching, as a matrix on the states of eight spins."""
    out, half = np.eye(256), np.arange(256)
    for a, b in m:
        differ = ((half >> a) ^ (half >> b)) & 1
        out = 2 * out[np.where(differ, half ^ (1 << a | 1 << b), half)] - out
    return out.ravel()


products = np.array([product(m) for m in eight])

y = np.zeros(len(P.keys))
for i, key in enumerate(P.keys):
    key, pairs = int(key), []
    while key:
        pairs.append((key >> 9 & 511, key & 511))
        key >>= 18
    if len(pairs) < 4:
        u = g.astype(complex)
        for axis, p in enumerate(pairs):
            for s in p:
                u = pauli(u, s, axis + 1)
        y[i] = np.vdot(g, u).real
        continue
    sites = tuple(sorted(s for p in pairs for s in p))
    if sites not in cache:
        other = [s for s in range(N) if s not in sites]
        half = np.arange(256)
        place = lambda which: sum(((half >> i) & 1) << s for i, s in enumerate(which))
        part = g[place(sites)[:, None] | place(other)[None, :]]
        cache[sites] = inverse @ (products @ (part @ part.T).ravel())
    y[i] = cache[sites][eight.index(tuple(sorted(tuple(sorted(map(sites.index, p))) for p in pairs)))]

print(f"energy per site {w[0]/N:.12f}, from moments {P.c @ y:.12f}")
assert abs(P.c @ y - w[0] / N) < 1e-11
print(f"stationarity: {P.B.shape[0]} equations, largest violation {abs(P.B @ y).max():.1e}")
assert abs(P.B @ y).max() < 1e-10
G = P.blocks_of(y)
for b, Gb in zip(P.blocks, G):
    low = min(np.linalg.eigvalsh(x)[0] for x in Gb)
    print(f"{'ground-state' if b.kind else 'Gram'} block of {b.n} operators: least eigenvalue {low:.1e}")
    assert low > -1e-11
assert (abs(y) <= P.most + 1e-10).all()
exact = y

rng = np.random.default_rng(1)
y = rng.normal(size=len(y))
X = [[(lambda a: a + a.T)(rng.normal(size=x.shape)) for x in Gb] for Gb in G]
one = sum((g * x).sum() * s for wt, Gb, Xb in zip(P.weights, P.blocks_of(y), X) for g, x, s in zip(Gb, Xb, wt))
assert abs(one - P.moments_of(X) @ y) < 1e-9 * abs(one)
print("maps are adjoint")

G, energy = P.blocks_of(exact), P.c @ exact
R = reduce(relax.Relaxation(certify.tables(kind, 4), (Fraction(1), value)))
start = np.concatenate([[1.0], np.zeros(len(R.keys) - 1)])
flat = lambda X: np.concatenate([x.ravel() for Xb in X for x in Xb])
S = solve.Solver(R)
short = np.concatenate([[1.0], S.solve(R.moments_of([[a - b for a, b in zip(x, y)] for x, y in zip(G, R.blocks_of(start))])[1:], S.beq)[0]])
print(f"short problem: {len(P.keys)} moments, {len(R.keys)} variables; it reproduces the exact matrices to "
      f"{abs(flat(R.blocks_of(short)) - flat(G)).max():.1e} and the energy to {abs(R.c @ short - energy):.1e}")
assert abs(flat(R.blocks_of(short)) - flat(G)).max() < 1e-5
print("all passed")
