"""Locked collinear domains. The projection cell is larger than the charge cell."""

from itertools import product
from plane import Plane, data, np, out
from validation import raising


def pattern(s, kind):
    assert s.pure
    basis = np.array(list(product(range(-10, 11), repeat=2)))
    U = np.rint(s.L @ np.linalg.inv(s.unit)).astype(int)
    if kind == "quarter":
        v = np.array([0.0, 0.25])
    elif kind == "long":
        # Shortest nonzero wave. Choose 01 if it is tied.
        h = basis[np.any(basis, axis=1)]
        norm = np.linalg.norm(h @ np.linalg.inv(s.L.T), axis=1)
        k = h[norm.argmin()]
        if abs(np.linalg.norm(np.linalg.inv(s.L.T)[1]) - norm.min()) < 1.0e-9:
            k = [0, 1]
        v = np.linalg.solve(U, k)
    else:
        raise ValueError(kind)
    np.testing.assert_allclose(U @ v, np.rint(U @ v), atol=1.0e-10)
    P = next(i for i in range(1, s.n + 1) if abs(i * v - np.rint(i * v)).max() < 1.0e-8)
    assert P >= 4 and P % 2 == 0
    g = np.rint(v * P).astype(int)
    lattice = np.rint(s.site @ np.linalg.inv(s.unit)).astype(int)
    r = lattice @ g % P
    assert (r < P // 2).sum() == s.m
    s.site = np.ascontiguousarray(s.site[np.argsort(r >= P // 2, kind="stable")])
    # Translation by P/2 phases exchanges the two equally sized groups.
    reps = []
    for i in range(P // 2):
        z = basis[(basis @ g) % (P // 2) == i] @ s.unit
        reps.append(z[np.linalg.norm(z, axis=1).argmin()])
    s.reps = np.array(reps)
    s.domainP = P
    s.domainV = v
    s.domainG = g
    s.domainQ = 2 * np.pi * np.linalg.solve(s.unit, v)
    s.domain = kind


def prepare(tag, source, kind, n, tw):
    d = data(source)
    assert d["spin"] == "pure" and "pattern" not in d
    s = Plane(n, tw, fit=source)
    pattern(s, kind)
    x = s.site + np.random.default_rng(55000 + n + tw).normal(size=(n, 2)) * 0.27
    basis = np.array(list(product(range(-10, 11), repeat=2)))
    b = basis[(basis @ s.domainG) % (s.domainP // 2) == 0]
    b = b[np.argsort(np.linalg.norm(b @ s.unit, axis=1))]
    u, v = next(
        (a, c) for a in b for c in b if round(np.linalg.det([a, c])) == len(s.reps)
    )
    # Check a primitive pair of generators *and* an exchange.
    h = next(a for a in b if (a @ s.domainG) % s.domainP == s.domainP // 2)
    z = s.ev(np.array([x, x + u @ s.unit, x + v @ s.unit, x + h @ s.unit]), 1)
    assert (z[:, 1] == z[0, 1]).all()
    diff = np.max(abs(z[:, 0] - z[0, 0]))
    spin = raising(s, x)
    assert diff < 1.0e-8 and spin < 1.0e-8
    # Order check away from the identification lattice.
    q = s.ev(x + s.reps[1], 1)[0]
    info = dict(
        order=s.domainP,
        g=s.domainG,
        q=s.domainQ,
        cosets=s.reps,
        cell=[u, v],
        exchange=h,
        translation=diff,
        raising=spin,
        oneStepLog=q[0] - z[0, 0],
        oneStepSign=q[1] * z[0, 1],
    )
    print(tag, tw, s.domainP, s.domainQ, diff, spin, info["oneStepLog"], flush=True)
    out("cell_" + tag + "1" + str(tw), info)
    out(
        tag,
        {
            k: d[k]
            for k in ["n", "spin", "rs", "w", "names", "params", "basis"]
            if k in d
        }
        | dict(parent=source, pattern=kind),
    )


if __name__ == "__main__":
    import sys

    source, tag, n = sys.argv[1:]
    for j in range(1 if int(n) == 64 else 2):
        for k, t in [("quarter", "Q"), ("long", "L")]:
            prepare(tag + t, source, k, int(n), j)
