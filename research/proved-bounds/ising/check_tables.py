"""Second implementation of the tables, written with dictionaries: random Gram entries of any cell must agree.

    python3 check_tables.py 8 8 1 1 400
"""
import sys
import relax          # first: it sets the number of threads
import numpy as np

TIMES = {("n", "n"): {"n": 1}, ("n", "+"): {"+": 1}, ("n", "-"): {}, ("+", "n"): {}, ("+", "+"): {}, ("+", "-"): {"n": 1},
         ("-", "n"): {"-": 1}, ("-", "+"): {"": 1, "n": -1}, ("-", "-"): {}}


def product(a, b):
    """Strings are dictionaries site -> letter; the result is a list of (string, coefficient)."""
    out = [({}, 1)]
    for s in set(a) | set(b):
        got = TIMES[a[s], b[s]] if s in a and s in b else {(a.get(s) or b.get(s)): 1}
        out = [({**w, **({s: c} if c else {})}, f * g) for w, f in out for c, g in got.items()]
    return out


def dagger(a):
    return {s: {"+": "-", "-": "+", "n": "n"}[c] for s, c in a.items()}


def commutator(lat, h, a):
    """[H, a] for H = -sum ZZ + h sum (2n - 1)."""
    out = []
    for i, j in lat.bonds:
        if i in a or j in a:
            for p in "+-":
                for q in "+-":
                    out += [(w, -f) for w, f in product({i: p, j: q}, a)] + [(w, f) for w, f in product(a, {i: p, j: q})]
    for s in a:
        out += [(w, 2 * h * f) for w, f in product({s: "n"}, a)] + [(w, -2 * h * f) for w, f in product(a, {s: "n"})]
    return out


def identify(lat, index, w, memo={}):
    """The one listed moment among all lattice images of a string and of its transpose."""
    key = tuple(sorted(w.items()))
    if key not in memo:
        found = set()
        for v in (w, dagger(w)):
            sites, chars = list(v), list(v.values())
            for g in lat.group[:, sites].tolist() if sites else [[]]:
                hi = lo = 0
                for s, c in zip(g, chars):
                    hi |= (c != "n") << s
                    lo |= (c != "+") << s
                if (hi, lo) in index:
                    found.add(index[hi, lo])
        assert len(found) == 1, (w, found)
        memo[key] = found.pop()
    return memo[key]


def mean(lat, index, y, words):
    return sum(f * y[identify(lat, index, w)] for w, f in words if sum(c != "n" for c in w.values()) % 2 == 0)


def letters(op, n):
    hi, lo = op
    return {s: ("-" if lo >> s & 1 else "+") if hi >> s & 1 else "n" for s in range(n) if (hi | lo) >> s & 1}


if __name__ == "__main__":
    W, P, a, b, count = map(int, sys.argv[1:6])
    lat, h = relax.Lattice(W, P, (bool(a), bool(b))), 3.05
    T = relax.chosen(lat, log=lambda *a, **k: None)
    R = relax.Relaxation(T, h)
    rng = np.random.default_rng(5)
    y = rng.normal(size=T.nkeys)
    index = {(int(m[0]) | int(m[1]) << 64, int(m[2]) | int(m[3]) << 64): i for i, m in enumerate(T.masks())}
    assert len(index) == T.nkeys
    print(T.nkeys, "moments", flush=True)
    for B, A in zip(R.blocks, R.A):
        full, worst = A @ y, 0
        for _ in range(count if B.kind == 0 else count // 20):
            i, j, r = rng.integers(B.n), rng.integers(B.n), rng.integers(lat.nc)
            x, z = letters(B.ops[i], lat.n), letters(lat.move(lat.trans[r], B.ops[j]), lat.n)
            if B.kind:
                words = [(w, f * g) for v, g in commutator(lat, h, z) for w, f in product(dagger(x), v)]
                words += [(w, f * g) for v, g in commutator(lat, h, x) for w, f in product(dagger(v), z)]
            else:
                words = product(dagger(x), z)
            worst = max(worst, abs(mean(lat, index, y, words) * B.scale[i] * B.scale[j] - full[B.gather[i, j, r]]))
        print("kind", B.kind, B.n, "operators, largest difference", worst, flush=True)
        assert worst < 1e-9
    e = mean(lat, index, y, [({i: p, j: q}, -1 / lat.n) for i, j in lat.bonds for p in "+-" for q in "+-"] + [({s: "n"}, 2 * h / lat.n) for s in range(lat.n)]) - h * y[0]
    assert abs(e - R.c @ y) < 1e-9
    print("energy agrees")
