"""Exact check of a lower-bound certificate.  See README.md for the theorem.

usage: python3 proof.py certificates/NAME.json          prints the proved bound per site and the cells covered
Floating point only proposes a factor R.  Every accepted statement is about integers:
  1. the averaging identity, with rational weights, on the infinite lattice and on each finite torus;
  2. A = (h - bound), written in a basis of integer vectors, equals R R^T + E exactly with E diagonally dominant.
"""
import json, sys, time
from fractions import Fraction as Fr
from itertools import combinations, product
from math import comb, lcm
import numpy as np
import lattices
from optimize import Problem, compose, as_swaps, lib

COUPLINGS = {"kagome": lambda a: lattices.kagome(), "shuriken": lambda a: lattices.shuriken(),
             "square": lattices.square, "chain": lattices.chain, "shastry": lattices.shastry}


def exact_weights(P, cert):
    """{permutation: weight} of the cluster operator h, as fractions, plus the constant from S.S = P/2 - 1/4."""
    lat, w, total = P.lat, {}, {}
    for swaps, x in cert["weights"]:                          # one representative per orbit, weight per member
        orbit = P.cluster_orbit(compose(*map(tuple, swaps)))
        for m in orbit:
            assert m not in w, "orbit listed twice"
            w[m] = Fr(x)
            k = P.key(dict(m)); total[k] = total.get(k, 0) + Fr(x)
    # condition: in every class of the lattice the weights add up to the class's coupling per site
    for k in set(total) | set(P.target):
        assert total.get(k, 0) == Fr(P.target.get(k, 0)) / 2, "averaging identity fails"
    for (x, y, z), mu in cert["commutators"]:                 # mu [H, A], A = P_xy P_yz - P_yz P_xy, symmetrised
        mu = Fr(mu)
        for g in P.group:
            t = [g[x], g[y], g[z]]
            bonds = {}
            for i in t:
                for q in P.around(P.pts[i]):
                    assert q in P.at, "commutator leaves the cluster"
                    bonds[tuple(sorted((i, P.at[q])))] = Fr(lat.coupling(lat, P.pts[i], q))
            pair = (((t[0], t[1]), (t[1], t[2])), ((t[1], t[2]), (t[0], t[1])))
            for b, J in bonds.items():
                for sign, (p, q) in zip((1, -1), pair):
                    for s2, sw in ((1, (b, p, q)), (-1, (p, q, b))):
                        m = compose(*sw)
                        inv = {v: u for u, v in m.items()}
                        for f in (m, inv):                    # the operator and its adjoint: real symmetric
                            k = tuple(sorted(f.items()))
                            w[k] = w.get(k, 0) + sign * s2 * J * mu / (2 * len(P.group))
    return {m: v for m, v in w.items() if v}, -sum(P.target.values()) / 4


def torus_check(P, w0, cell):
    """The two-spin and four-spin part of h, averaged over every translation and point operation of the
    torus, is exactly H / N; and the cluster with its neighbours sits on the torus without overlap."""
    lat, (L1, L2) = P.lat, cell
    T = lat.T
    nb = len(lat.basis)
    N = L1 * L2 * nb
    def site(p):
        c1, c2, b = lat.cell(p)
        return ((c1 % L1) * L2 + c2 % L2) * nb + b
    halo = set(P.pts) | {q for p in P.pts for q in P.around(p)}
    assert len({site(p) for p in P.pts}) == P.n and len({site(p) for p in halo}) == len(halo), "cluster wraps"
    def reduced(pairs):
        """A permutation's form up to torus translations, and how many translations keep it in place."""
        best, shifts = None, set()
        for (a, b, _), _ in pairs:
            k = tuple(sorted((((c1 - a) % L1, (c2 - b) % L2, u), ((d1 - a) % L1, (d2 - b) % L2, v)) for (c1, c2, u), (d1, d2, v) in pairs))
            if best is None or k < best: best, shifts = k, set()
            if k == best: shifts.add((a % L1, b % L2))
        return best, len(shifts)
    total = {}
    for m, x in w0.items():
        for op in lat.ops:
            f = [(lat.cell(lat.act(op, P.pts[a])), lat.cell(lat.act(op, P.pts[b]))) for a, b in m]
            k, s = reduced(f)
            total[k] = total.get(k, 0) + x * s
    want = {}
    for b in lat.basis:
        for q in P.around(b):
            u, v = lat.cell(b), lat.cell(q)
            k, s = reduced([(u, v), (v, u)])
            want[k] = Fr(lat.coupling(lat, b, q)) / 2         # H = sum J (P/2 - 1/4), one swap per bond
    got = {k: v * nb / len(lat.ops) for k, v in total.items() if v}
    assert got == want, "torus average is not H"
    return N


def sector_matrix(P, q, W, D):
    """Integer matrix D <u_r| sum W_m m |u_s> in the basis u_r = signed sums over orbits, and the norms."""
    A = np.zeros((q["d"], q["d"]), dtype=np.float64)          # integers far below 2^53
    rep, size = q["rep"], np.rint(q["f"] ** 2).astype(np.int64)
    r = np.arange(q["d"])
    for m, x in W.items():
        s = rep.copy()
        for a, b in as_swaps(dict(m)):
            t = ((s >> np.uint32(a)) ^ (s >> np.uint32(b))) & np.uint32(1)
            s ^= (t << np.uint32(a)) | (t << np.uint32(b))
        j = q["ix"][s]; ok = j >= 0
        np.add.at(A, (r[ok], j[ok]), float(int(x * D)) * size[ok] * q["sg"][s[ok]])
    assert np.array_equal(A, A.T), "operator does not commute with the symmetry"
    return A, size


def positive(A):
    """Exact proof that the symmetric integer matrix A (entries as float64) is positive definite."""
    n = len(A)
    top = int(np.abs(A).max())
    bits = 40 - (int(np.sqrt(A.diagonal().max())) + 1).bit_length()    # R entries stay below 2^40
    room = max(n * 2.0 ** (42 - 2 * bits), 1e-9 * top)       # leaves the remainder a positive diagonal
    try:
        R = np.linalg.cholesky(A - room * np.eye(n))
    except np.linalg.LinAlgError:
        return False
    R *= 2.0 ** bits; np.rint(R, out=R)
    hi = np.rint(R / 2.0 ** 20); R -= hi * 2.0 ** 20; lo = R             # R = 2^20 hi + lo, all integers
    for a, b in ((hi, hi), (hi, lo), (lo, lo)):              # every dot product is below 2^53: exact
        assert np.sqrt((a * a).sum(1).max() * 1.01) * np.sqrt((b * b).sum(1).max() * 1.01) < 2 ** 52
    assert top < 2 ** 62 / 2 ** (2 * bits - 20)
    x = (hi @ lo.T).astype(np.int64); x += x.T.copy()
    hh = (hi @ hi.T).astype(np.int64); assert np.abs(hh).max() < 2 ** 42
    rest = A.astype(np.int64) * (1 << (2 * bits - 20)) - hh * (1 << 20) - x
    del hh, x
    assert np.abs(rest).max() < 2 ** 41
    rest = rest * (1 << 20) - (lo @ lo.T).astype(np.int64)     # = 2^(2 bits) A - R R^T exactly
    assert -2 ** 62 < rest.min() and rest.max() < 2 ** 62
    dia = rest.diagonal() >> 14                              # rounded down
    rest[np.diag_indices(n)] = 0
    np.abs(rest, out=rest); rest >>= 14; rest += 1           # rounded up, so the row sums cannot overflow
    assert n < 2 ** 14
    return bool((dia > rest.sum(1)).all())                   # diagonal positive and dominant


def check(cert, cells=True, verbose=True):
    lat = COUPLINGS[cert["lattice"]](cert.get("coupling"))
    P = Problem(lat, [tuple(p) for p in cert["cluster"]], triple=False)
    W, const = exact_weights(P, cert)
    bound = Fr(cert["bound"])
    sizes = []
    if cells:
        two = {m: x for m, x in exact_weights(P, dict(cert, commutators=[]))[0].items()}
        for c in cert["cells"]: sizes.append(torus_check(P, two, c))
    D = lcm(*[x.denominator for x in W.values()], (bound - const).denominator)
    e = (bound - const) * D
    assert sum(q["d"] for q in P.sectors) == comb(P.n, P.n // 2)  # S^z = 0 (or 1/2) holds every multiplet
    for q in P.sectors:
        A, size = sector_matrix(P, q, W, D)
        assert np.abs(A).max() < 2 ** 50 and e.denominator == 1
        A[np.diag_indices(len(A))] -= float(int(e)) * size
        if not positive(A):
            return False, bound, sizes
        if verbose: print(f"  sector {q['chi']} dimension {q['d']}: positive", flush=True)
    return True, bound, sizes


if __name__ == "__main__":
    for name in sys.argv[1:]:
        t = time.time()
        cert = json.load(open(name))
        ok, bound, sizes = check(cert)
        print(f"{name}: E0/N >= {bound} = {float(bound):.7f}  {'PROVED' if ok else 'NOT PROVED'}  for N = {sizes}  ({time.time() - t:.0f} s)")
        if not ok: sys.exit(1)
