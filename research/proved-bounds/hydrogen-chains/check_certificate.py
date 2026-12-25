"""The identity behind the floors for the stored certificates themselves, at full size, on random states.

    python3 check_certificate.py chain_22_O_R1.8_sto6g [number of configurations]

The state is a random sum of configurations (bit strings of 2 r spin orbitals) with N electrons and any S_z. Every operator acts on it bit by bit,
so the sums of squares and the two-body density matrix do not use algebra.py or model.py. Then <H> must equal the sum of squares plus
the constant and the two-body rest that proof.py computes."""
import sys
import certify
import model
import numpy as np
import proof
import scipy.sparse as sp


def act(strings, state):
    """sum of f * string on the state; a string is a list of (1 for c' or 0 for c, mode), the last one acts first."""
    out = {}
    for f, string in strings:
        for n, x in state.items():
            for dag, j in reversed(string):
                if (n >> j & 1) == dag: break
                if (n & ((1 << j) - 1)).bit_count() & 1: x = -x
                n ^= 1 << j
            else:
                out[n] = out.get(n, 0) + f * x
    return out


def adjoint(strings): return [(f, [(1 - d, j) for d, j in reversed(s)]) for f, s in strings]


def raised(strings, r):
    """Commutator with S+ = sum c'_up c_dn: c'_dn becomes c'_up and c_up becomes - c_dn. Modes: up 0 to r - 1, down r to 2 r - 1."""
    out = []
    for f, s in strings:
        for i, (d, j) in enumerate(s):
            if d and j >= r: out.append((f, s[:i] + [(1, j - r)] + s[i + 1:]))
            if not d and j < r: out.append((-f, s[:i] + [(0, j + r)] + s[i + 1:]))
    return out


def vectors(ops, state):
    """Row i: operator i on the state."""
    at, rows, cols, vals = {}, [], [], []
    for i, o in enumerate(ops):
        for n, x in act(o, state).items():
            rows.append(i); cols.append(at.setdefault(n, len(at))); vals.append(x)
    return sp.csr_matrix((vals, (rows, cols)), shape=(len(ops), max(len(at), 1)))


def gram(ops, state):
    V = vectors(ops, state)
    return (V.conj() @ V.T).toarray()


def test(name, count, rng):
    N, e0, h, eri, (image, _) = model.integrals(name)
    r = len(h)
    Z, triples = certify.load(name, r, image)
    half, more = triples["half"], triples["more"]
    up, dn = (lambda p: p), (lambda p: p + r)
    states = {sum(1 << (p + r * (p % 2)) for p in range(N))}                # alternating spins, then random moves nearby, also with spin flips
    while len(states) < count:
        n = int(rng.choice(np.array(list(states), dtype=object)))
        for _ in range(rng.integers(1, 3)):
            p = int(rng.integers(r)); q = int(np.clip(p + rng.integers(-3, 4), 0, r - 1))
            a, b = p + r * int(rng.integers(2)), q + r * int(rng.integers(2))
            if n >> a & 1 and not n >> b & 1: n ^= 1 << a | 1 << b
        states.add(n)
    x = rng.normal(size=count) + 1j * rng.normal(size=count)
    state = dict(zip(states, x / np.linalg.norm(x)))
    both = [(p, q) for p in range(r) for q in range(r)]
    one = sum(gram([[(1, [(0, s(p))])] for p in range(r)], state) for s in (up, dn))
    two = sum(gram([[(1, [(0, t(b)), (0, s(a))])] for a, b in both], state) for s in (up, dn) for t in (up, dn))     # <c'_ps c'_rt c_bt c_as>, row (p, r)
    Gamma = two.reshape((r,) * 4).transpose(0, 2, 1, 3)
    energy = lambda f, g, k: (f + np.sum(g * one) + np.sum(k * Gamma)).real
    s2 = .5**.5
    S = [[((s2 if p == q else 1) * s2 * f, [(0, a), (0, b)]) for f, a, b in ((1, p, q + r), (-1, p + r, q))] for p, q in zip(*np.triu_indices(r))]
    T = [[[(s2, [(0, p), (0, q + r)]), (s2, [(0, p + r), (0, q)])] for p, q in zip(*np.triu_indices(r, 1))]]
    T += [[[(1, [(0, p + s), (0, q + s)])] for p, q in zip(*np.triu_indices(r, 1))] for s in (0, r)]
    E = [[(1, [(1, p), (0, q)]), (1, [(1, p + r), (0, q + r)])] for p, q in both]
    V = [[[(1, [(1, p), (0, q)]), (-1, [(1, p + r), (0, q + r)])] for p, q in both]]
    V += [[[(2**.5, [(1, p + s), (0, q + r - s)])] for p, q in both] for s in (0, r)]
    A = [[[(1, [(0, a)])] for a in range(r)] + [[(1, [(1, a + s), (0, b + s), (0, c)]) for s in (0, r)] for a, b, c in half.tolist()]]
    A.append([raised(o, r) for o in A[0]])
    B = [[[(1, [(1, a + r), (0, b), (0, c)])] for a, b, c in more.tolist()]]
    for f in (3**-.5, .5, 3**-.5): B.append([[(f * g, s) for g, s in raised(o, r)] for o in B[-1]])
    Z = [proof.lifted(z) for z in Z]
    square = lambda z, ops: np.sum(z * gram(ops, state)).real
    back = lambda ops: [adjoint(o) for o in ops]
    parts = dict(holes=square(Z[0], back(S)) + sum(square(Z[1], back(t)) for t in T), moved=square(Z[2], E) / 2 + sum(square(Z[3], v) for v in V) / 2,
                 half=sum(square(Z[4], a) + square(Z[4], back(a)) for a in A) / 2, more=sum(square(Z[5], b) + square(Z[5], back(b)) for b in B) / 4)
    const, k = proof.collect(N, e0, h, eri, *Z, **triples)
    left, rest = energy(e0, h, eri / 2), energy(const.x, 0 * h, k.x)
    pairs = np.einsum("ppqq", Gamma).real
    print(f"{name}: {count} configurations, S_z from {min(2 * (n & ((1 << r) - 1)).bit_count() - N for n in states) / 2} to "
          f"{max(2 * (n & ((1 << r) - 1)).bit_count() - N for n in states) / 2}; pairs {pairs / 2:.6f} = {N * (N - 1) / 2}\n"
          f"  <H> = {left:.9f}; squares {', '.join(f'{a} {b:.6f}' for a, b in parts.items())}; constant and two-body rest {rest:.9f}\n"
          f"  difference of both sides {left - rest - sum(parts.values()):.1e}; floor {proof.floor(N, e0, h, eri, *Z, **triples):.6f}", flush=True)
    assert abs(left - rest - sum(parts.values())) < 1e-8 and min(parts.values()) >= 0


if __name__ == "__main__":
    test(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 40, np.random.default_rng(3))
