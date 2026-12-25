"""Test on 16 sites, where the ground state is known exactly: its moments must satisfy everything the relaxation assumes.

Reflection positivity holds for J2 <= J1/2; larger couplings serve as a control.

    python3 check_exact.py 1/2 small      # a few operators; without "small" the full set, about an hour
"""
import sys
from fractions import Fraction
import relax
import numpy as np
from scipy.sparse.linalg import LinearOperator, eigsh
from certify import problem

value = Fraction(sys.argv[1])
P = problem("square", 4, value, full=True, small=len(sys.argv) > 2)
print(f"{len(P.keys)} moments, {[b.n for b in P.families]} operators", flush=True)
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
        values = []
        for m in eight:
            u = g
            for a, b in m:
                u = dot(u, sites[a], sites[b])
            values.append(g @ u)
        cache[sites] = inverse @ values
    y[i] = cache[sites][eight.index(tuple(sorted(tuple(sorted(map(sites.index, p))) for p in pairs)))]

print(f"energy per site {w[0]/N:.12f}, from moments {P.c @ y:.12f}")
assert abs(P.c @ y - w[0] / N) < 1e-11
print(f"stationarity: {P.B.shape[0]} equations, largest violation {abs(P.B @ y).max(initial=0):.1e}")
assert abs(P.B @ y).max(initial=0) < 1e-10
names = {0: "Gram", 1: "ground-state"}
for b, Gb in zip(P.families, P.blocks_of(y)):
    low = min(np.linalg.eigvalsh(x)[0] for x in Gb)
    mirror = b not in P.blocks
    print(f"{'mirror' if mirror else names[b.kind]} block of {b.n} operators ({max(map(len, Gb))} at most in one matrix): least eigenvalue {low:.1e}")
    assert low > -1e-11 or (mirror and value > Fraction(1, 2))
assert (abs(y) <= P.most + 1e-10).all()


def operator(t, s, v):
    """One component of a multiplet applied to a vector, with the phases of words.cpp."""
    X = lambda v, a: pauli(v, a, 1)
    Y = lambda v, a: pauli(v, a, 2)
    Z = lambda v, a: pauli(v, a, 3)
    if t == 0: return 1j * Z(v, s[0])
    if t == 1: return X(Y(v, s[1]), s[0]) - Y(X(v, s[1]), s[0])
    if t == 2: return 1j * Z(dot(v, s[1], s[2]), s[0])
    if t == 3: return v
    if t == 4: return dot(v, *s)
    if t == 5: return 1j * sum(z * pauli(pauli(pauli(v, s[2], c), s[1], b), s[0], a) for a, b, c, z in
                               ((1, 2, 3, 1), (2, 3, 1, 1), (3, 1, 2, 1), (1, 3, 2, -1), (3, 2, 1, -1), (2, 1, 3, -1)))
    if t == 6: return X(Y(v, s[1]), s[0]) + Y(X(v, s[1]), s[0])
    if t == 9: return dot(dot(v, *s[2:]), *s[:2])
    if t == 10: return operator(1, s[:2], dot(v, *s[2:]))
    raise ValueError(t)


# Mirror entries from state vectors: theta(O) has every site replaced by its mirror image, a sign for each spin and the complex conjugate phase.
rng = np.random.default_rng(1)
psi, worst, count = g.astype(complex), 0, 0
for b in P.families[len(P.blocks):]:
    entries = (P.A[b.source] @ y)[b.gather] * b.sign
    for _ in range(60):
        p, q, up = rng.integers(b.n), rng.integers(b.n), rng.integers(4)
        (j, x), (i, u) = b.members[p], b.members[q]
        (t, s), (t2, s2) = b.block.ops[j], b.block.ops[i]
        move = lambda s, x, y: tuple(P.lat.trans[(x % 4) * 4 + y % 4][a] for a in s)
        left = tuple((3 - a // 4) * 4 + a % 4 for a in move(s, x, 0))
        # theta(O) = conj(phase) (-1)^n (mirrored product); as a matrix element <theta(O_p) O_q> = <(theta(O_p))^+ psi | O_q psi>
        n = {0: 1, 1: 2, 2: 3, 3: 0, 4: 2, 5: 3, 6: 2, 9: 4, 10: 4}[t]
        bra = (-1)**n * operator(t, left, psi)       # (theta O)^+ = (-1)^n (mirrored O with its own phase)
        ket = operator(t2, move(s2, u, up), psi)
        if b.kind:                                   # 2 <theta(O_p) (H - E) O_q> with the integer couplings of words.cpp
            ket = 8 * P.unit * (hamiltonian(ket) - w[0] * ket)
        direct = np.vdot(bra, ket) * b.block.scale[j] * b.block.scale[i]
        worst, count = max(worst, abs(direct - entries[p, q, up])), count + 1
print(f"{count} mirror entries against state vectors: largest difference {worst:.1e}")
assert worst < 1e-11
y = rng.normal(size=len(y))
G = P.blocks_of(y)
X = [[(lambda a: a + a.T)(rng.normal(size=x.shape)) for x in Gb] for Gb in G]
one = sum((g * x).sum() * s for wt, Gb, Xb in zip(P.weights, G, X) for g, x, s in zip(Gb, Xb, wt))
assert abs(one - P.moments_of(X) @ y) < 1e-9 * abs(one)
square = sum((g * g).sum() * s for wt, Gb in zip(P.weights, G) for g, s in zip(Gb, wt))
assert abs(square - y @ (P.normal() @ y)) < 1e-9 * square
print("maps are adjoint, normal matrix agrees; all passed")
