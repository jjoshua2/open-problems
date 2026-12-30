"""Re-derive all 18 atomic-sector floors used by the molecules, with code that shares nothing with the package.

Usage: audit_atoms.py PACKAGE_DIR ATOMIC_BUNDLE_DIR
Needs python-flint for exact characteristic polynomials.

What differs from the package's checkers:
  * all 18 sectors are replayed (independent_united.py replays 4 and reads the other 14 from a CSV);
  * radial functions come from the recurrence that solves the radial Schroedinger equation;
  * the interval ends are recovered from the weights by exact (cube) roots, no dyadic pattern is assumed;
  * negative eigenvalues are counted by Descartes' rule on the exact characteristic polynomial, which is
    exact for real-rooted polynomials and also handles singular matrices.
"""
import json, sys
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial
from pathlib import Path
from flint import fmpq, fmpq_mat

E_LOW = Q(2718, 1000)
assert sum(Q(1, factorial(i)) for i in range(8)) > E_LOW


def cube_root(x):
    def root(n):
        r = round(n ** (1 / 3)) if n < 2**50 else 1 << (n.bit_length() // 3 + 1)
        while r**3 > n:
            r = (2 * r + n // r**2) // 3 if r**3 > n else r
        while (r + 1) ** 3 <= n:
            r += 1
        assert r**3 == n, "interval end is not rational"
        return r
    return Q(root(x.numerator), root(x.denominator))


def one_body(best):
    """Terms c * r^p * exp(-t r) and a constant C with  sum_{i<j} 1/r_ij >= sum_i V(r_i) + C."""
    V, C = {}, Q(0)
    def add(t, p, c):
        V[t, p] = V.get((t, p), Q(0)) + c
    def scalar(w, t, q):          # w exp(-t(r_i+r_j))
        nonlocal C
        assert w > 0 and t > 0 and q >= Q(1, 2)
        add(t, 0, w * q); add(2 * t, 0, -w / 2); C -= w * q * q / 2
    def vector(w, t, q):          # w exp(-t(r_i+r_j)) (r_i r_j + x_i.x_j)
        nonlocal C
        assert w > 0 and t > 0 and q >= Q(1, 2)
        add(t, 1, w * q / t); add(2 * t, 2, -w); C -= w * q * q / (2 * t * t)
    kind, qs = best["method"], [Q(x) for x in (best["q"] if isinstance(best["q"], list) else [best["q"]])]
    if kind in ("single", "angular"):
        t = Q(best["kappa" if kind == "single" else "k0"])
        scalar(E_LOW * t, t, qs[0])
        if kind == "single":
            assert len(qs) == 1
        qs = qs[1:]
    if kind in ("multi", "angular"):
        nodes = [(Q(a), Q(b)) for a, b in best["nodes" if kind == "multi" else "angular_nodes"]]
        assert len(nodes) == len(qs)
        a = Q(0)                  # intervals [a,b] follow each other, so they cannot overlap
        for (w, t), q in zip(nodes, qs):
            if kind == "multi":   # 1/s = int exp(-ts) dt
                b = a + w
                assert t == (a + b) / 2
                scalar(w, t, q)
            else:                 # 1/s^3 = int t^2/2 exp(-ts) dt
                b = cube_root(6 * w + a**3)
                assert t == (b**4 - a**4) / 8 / w
                vector(w, t, q)
            assert b > a
            a = b
    else:
        assert kind == "single"
    return V, C


@lru_cache(None)
def radial(n, l, Z):
    c = [Q(1)]
    for i in range(n - l - 1):
        c.append(c[-1] * Q(2 * Z, n) * (i + l + 1 - n) / ((i + 1) * (i + 2 * l + 2)))
    return c                      # u = r^(l+1) exp(-Z r/n) sum c_i r^i


@lru_cache(None)
def moment(n, m, l, Z, t, p):
    a = Q(Z, n) + Q(Z, m) + t
    s = Q(0)
    for i, x in enumerate(radial(n, l, Z)):
        for j, y in enumerate(radial(m, l, Z)):
            e = 2 * l + 2 + i + j + p
            s += x * y * factorial(e) / a ** (e + 1)
    return s


def negatives(M):
    k = len(M)
    p = fmpq_mat(k, k, [fmpq(x.numerator, x.denominator) for row in M for x in row]).charpoly()
    s = [(-1) ** i * p[i] for i in range(k + 1)]
    s = [x > 0 for x in s if x != 0]
    return sum(a != b for a, b in zip(s, s[1:]))


def atomic_floor(best):
    N, Z, k = best["N"], best["Z"], best["k"]
    up, dn = best["spin"]
    assert up + dn == N and up >= dn >= 0
    V, C = one_body(best)
    VV = {}
    for (t, p), c in V.items():
        for (u, q), d in V.items():
            VV[t + u, p + q] = VV.get((t + u, p + q), Q(0)) + c * d
    given = {(l, j): Q(x) for l, j, x, _ in best["levels"]}
    spectrum, exact = [], 0
    for l in range(4):
        ns = range(l + 1, l + k + 1)
        mat = lambda W: [[sum(c * moment(n, m, l, Z, t, p) for (t, p), c in W.items()) for m in ns] for n in ns]
        S = mat({(Q(0), 0): Q(1)})
        assert all((S[i][j] > 0) if i == j else (S[i][j] == 0) for i in range(k) for j in range(k))
        v, vv = mat(V), mat(VV)
        q0 = -Q(Z * Z, 2 * (l + k + 1) ** 2)
        for j in range(4 - l):
            bare, x = -Q(Z * Z, 2 * (l + 1 + j) ** 2), given[l, j]
            if x > bare:
                assert x < q0
                M = [[v[a][b] + ((bare_n(Z, l + 1 + a) - x) * S[a][a] if a == b else 0)
                      - (vv[a][b] - sum(v[a][h] * v[h][b] / S[h][h] for h in range(k))) / (q0 - x)
                      for b in range(k)] for a in range(k)]
                assert negatives(M) <= j, (l, j)
                exact += 1
            spectrum += [x] * (2 * l + 1)
    spectrum = sorted(spectrum + [-Q(Z * Z, 50)] * N)
    return sum(spectrum[:up]) + sum(spectrum[:dn]) + C, exact


def bare_n(Z, n):
    return -Q(Z * Z, 2 * n * n)


def witnesses(package, bundle):
    batch = {r["id"]: r for r in json.load(open(bundle / "batch_results.json"))}
    for a in json.load(open(package / "atomic_floors.json")):
        yield a, (a["witness"] if "witness" in a else batch[a["source_id"]])["best"]


if __name__ == "__main__":
    package, bundle = map(Path, sys.argv[1:3])
    for a, best in witnesses(package, bundle):
        assert (best["Z"], best["N"], best["spin"][0] - best["spin"][1]) == (a["Z"], a["N"], a["atomic_spin"])
        value, exact = atomic_floor(best)
        assert value == Q(a["bound"]), (a["Z"], a["N"], value, a["bound"])
        print(f"PASS Z={a['Z']:2} N={a['N']:2} 2S_z={a['spin']} from {a['atomic_spin']}  {best['method']:8} {exact:2} exact counts  floor {float(value):.6f}", flush=True)
