"""Test of the operator algebra on a small cell whose ground state is known exactly.

Its moments must satisfy everything the relaxation assumes: energy, stationarity, positive blocks.

    python3 check_exact.py 'triangular((4,4))' 'pairs=8,triples=6,fours=6' 1,0
"""
import sys
from fractions import Fraction
import numpy as np
from scipy.sparse.linalg import LinearOperator, eigsh
import relax
from lattices import *
from relax import Relaxation

lat = eval(sys.argv[1])
P = Relaxation(eval(f"operators(lat, {sys.argv[2]})"), [Fraction(x) for x in sys.argv[3].split(",")])
N = lat.n
assert N <= 20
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


w, v = eigsh(LinearOperator((1 << N,) * 2, matvec=hamiltonian, dtype=float), k=6, which="SA", tol=1e-12)
order = np.argsort(w)
w, v = w[order], v[:, order]
ground = v[:, w < w[0] + 1e-8]
print(f"energy per site {w[0]/N:.12f}, {ground.shape[1]} ground states, next {w[ground.shape[1]:][:1]/N}")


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
inverse, cache = np.linalg.pinv(gram, rcond=1e-10), {}


def moment(key, g):
    pairs, first = [], key >> 61                                    # 8 bits per site, see key() in words.cpp
    key &= (1 << 61) - 1
    while key:
        pairs.append([key >> 8 & 255, key & 255])
        key >>= 16
    if first:
        pairs[-1][0] = first
    if len(pairs) < 4:
        u = g.astype(complex)
        for axis, p in enumerate(pairs):
            for s in p:
                u = pauli(u, s, axis + 1)
        return np.vdot(g, u).real
    sites = tuple(sorted(s for p in pairs for s in p))
    if (sites, id(g)) not in cache:
        values = []
        for m in eight:
            u = g
            for a, b in m:
                u = dot(u, sites[a], sites[b])
            values.append(g @ u)
        cache[sites, id(g)] = inverse @ values
    return cache[sites, id(g)][eight.index(tuple(sorted(tuple(sorted(map(sites.index, p))) for p in pairs)))]


# A moment of the averaged state: mean over the lattice symmetries (keys are orbits) and, if needed, over the ground states.
rng = np.random.default_rng(0)
unique = ground.shape[1] == 1
if not unique:
    print("ground state not unique: averaging over the space and over a sample of symmetries is not implemented; stopping")
    sys.exit(1)
y = np.array([moment(int(k), ground[:, 0]) for k in P.keys])
print(f"energy from moments {P.c @ y:.12f}")
assert abs(P.c @ y - w[0] / N) < 1e-11
print(f"stationarity: {P.B.shape[0]} equations, largest violation {abs(P.B @ y).max() if P.B.shape[0] else 0:.1e}")
assert P.B.shape[0] == 0 or abs(P.B @ y).max() < 1e-10
for b, Gb in zip(P.blocks, P.blocks_of(y)):
    low = min(np.linalg.eigvalsh(x)[0] for x in Gb)
    print(f"{'ground-state' if b.kind else 'Gram'} block of {b.n} operators: least eigenvalue {low:.1e}")
    assert low > -1e-11
assert (abs(y) <= P.most + 1e-10).all()
X = [[(lambda a: a + a.T)(rng.normal(size=(b.n, b.n))) for _ in b.k] for b in P.blocks]
v = [rng.normal(size=len(b.entries)) for b in P.blocks]
one = sum((g * x).sum() * s for wt, Gb, Xb in zip(P.weights, P.blocks_from(v), X) for g, x, s in zip(Gb, Xb, wt))
assert abs(one - sum(a @ b for a, b in zip(P.entries_of(X), v))) < 1e-9 * abs(one)
print("maps are adjoint; all passed")
