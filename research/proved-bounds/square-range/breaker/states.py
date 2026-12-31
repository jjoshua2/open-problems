"""Explicit states for mine.cpp: products of clusters on an L1 x L2 cell, each cluster in a spin-rotation invariant real state.

    python3 states.py L1 L2 seed out_prefix kind [kind ...]

kinds:  cell:p,q:g        one cluster = the whole p x q unit cell (compact), g = ground state of the open J1-J2 patch (J2 from env), r = random mixture
        far:p,q:c1+c2+..  the p q sites of the unit cell are dealt at random to clusters of c1, c2, .. sites and every site is
                          moved by a random multiple of the period: random long-range singlets (c = 2) or random invariant states
All images under the translations of the unit cell and the point group (4 operations on a rectangle) are written too."""
import itertools
import os
import struct
import sys
import numpy as np
L1, L2, seed, out = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
rng = np.random.default_rng(seed)
J2 = float(os.environ.get("J2", 0.5))


def heisenberg(q, bonds):
    n = 1 << q; st = np.arange(n); H = np.zeros((n, n))
    for a, b, j in bonds:                                       # S.S = (2 swap - 1) / 4
        sw = np.where(((st >> a) ^ (st >> b)) & 1, st ^ (1 << a | 1 << b), st)
        H[sw, st] += j / 2; H[st, st] -= j / 4
    return H


def level(H, pick):
    """Normalised projector on a whole level; pick from the list of levels."""
    w, v = np.linalg.eigh(H)
    cut = np.concatenate([[0], np.nonzero(np.diff(w) > 1e-8)[0] + 1, [len(w)]])
    l = pick(len(cut) - 1)
    u = v[:, cut[l]:cut[l + 1]]
    return u @ u.T / u.shape[1]


def invariant(q):
    """Random mixture of two levels of random Heisenberg models: spin-rotation and time-reversal invariant."""
    rho, p = 0, rng.uniform(0.2, 0.8)
    for weight in (p, 1 - p):
        H = heisenberg(q, [(a, b, rng.normal()) for a in range(q) for b in range(a)])
        rho = rho + weight * level(H, lambda m: int(rng.integers(0, max(1, m // 3))))
    return rho


def table(rho):
    q = int(np.log2(len(rho))); n = 1 << q; st = np.arange(n)
    t = np.zeros(1 << (2 * q))
    spread = np.array([sum(((s >> k) & 1) << (2 * k) for k in range(q)) for s in st])      # bit k -> digit k
    ones = np.array([bin(s).count("1") for s in st])
    had = np.array([[(-1.0)**bin(z & b).count("1") for b in st] for z in st]) if q <= 8 else None
    for x in st:
        W = had @ rho[st, st ^ x]                                # Tr rho X^x Z^z = sum_b (-1)^(z.b) <b|rho|b^x>
        ny = ones[x & st]
        val = np.where(ny % 4 == 0, W, np.where(ny % 4 == 2, -W, 0))
        assert abs(W[ny % 2 == 1]).max(initial=0) < 1e-9
        # digit 1 X (x, no z), 2 Y (x and z), 3 Z (z only)
        code = spread[x & ~st & (n - 1)] * 1 + spread[x & st] * 2 + spread[~x & st & (n - 1)] * 3
        t[code] = val
    assert abs(t[0] - 1) < 1e-9
    return t


def write(name, p, q, clusters, tables):
    """clusters: list of lists of integer points; together with the translations by (p, 0) and (0, q) they cover the cell once."""
    assert L1 % p == 0 and L2 % q == 0
    N = L1 * L2; cl, pos, typ = -np.ones(N, int), np.zeros(N, int), []
    for X in range(0, L1, p):
        for Y in range(0, L2, q):
            for k, c in enumerate(clusters):
                for m, (x, y) in enumerate(c):
                    s = (x + X) % L1 * L2 + (y + Y) % L2
                    assert cl[s] < 0
                    cl[s], pos[s] = len(typ), m
                typ.append(k)
    assert (cl >= 0).all()
    sites = np.array(list(itertools.product(range(L1), range(L2))))
    images = []
    for a, b in itertools.product((1, -1), repeat=2):
        for swap in ((0, 1) if L1 == L2 else (0,)):
            g = sites * [a, b]
            g = g[:, ::-1] if swap else g
            for t in itertools.product(range(p), range(q)):
                h = (g + t) % [L1, L2]
                images.append(h[:, 0] * L2 + h[:, 1])
    with open(name, "wb") as f:
        w = lambda a: f.write(np.asarray(a, dtype="<i4").tobytes())
        w([L1, L2, len(typ), len(tables), len(images)]); w(cl); w(pos); w(typ)
        for t in tables:
            w([int(np.log2(len(t)) / 2)]); f.write(t.astype("<f8").tobytes())
        for g in images: w(g)
    print(name, "clusters", len(typ), "images", len(images), flush=True)


for number, kind in enumerate(sys.argv[5:]):
    word, size, what = kind.split(":")
    p, q = map(int, size.split(","))
    points = list(itertools.product(range(p), range(q)))
    if word == "cell":
        if what == "g":
            bonds = [(a, b, 1.0 if d == 1 else J2) for a in range(p * q) for b in range(a)
                     for d in [sum((u - v)**2 for u, v in zip(points[a], points[b]))] if d in (1, 2)]
            rho = level(heisenberg(p * q, bonds), lambda m: 0)
        else:
            rho = invariant(p * q)
        clusters, tables = [points], [table(rho)]
    else:
        sizes = [int(c) for c in what.split("+")]
        assert sum(sizes) == p * q
        order = rng.permutation(len(points)); clusters, tables, at = [], [], 0
        for c in sizes:
            clusters.append([(int(points[i][0] + p * rng.integers(0, L1 // p)), int(points[i][1] + q * rng.integers(0, L2 // q))) for i in order[at:at + c]])
            at += c
            tables.append(table(level(heisenberg(2, [(0, 1, 1.0)]), lambda m: 0) if c == 2 else invariant(c)))
    write(f"{out}_{number}_{kind.replace(':', '_').replace(',', 'x')}.st", p, q, clusters, tables)
