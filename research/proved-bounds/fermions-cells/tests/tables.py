"""Rows of the expansion tables against Wick's theorem, on an 8 by 8 cell.

    python3 tests/tables.py [entries per block] [seed]

States: mixed Gaussian states with random occupations f_up(k), f_down(k) that have the symmetry of the square, averaged over spin rotations (six
Gauss-Legendre nodes: exact up to rank 11). For random entries (i, j, r) of every block the mean of O_i' T_r O_j is computed from the operators as they are
defined, without normal ordering, and compared with (table row) . (basis moments); every basis moment is the mean of one product. The same for the
commutators behind the equalities. wick.cpp was written by the referee of ../fermions.
"""
import os
import subprocess
import sys
import time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import certify
import relax
import numpy as np

UP, DN = 0, 1
BUILD = os.path.join(os.path.dirname(HERE), "build")
ONLY = int(sys.argv[1]) if len(sys.argv) > 1 else 20000
rng = np.random.default_rng(int(sys.argv[2]) if len(sys.argv) > 2 else 0)


def means(L, states, polys, entries):
    exe, fn = os.path.join(BUILD, "wick"), os.path.join(BUILD, f"wick{os.getpid()}.bin")
    if not os.path.exists(exe):
        subprocess.run(["g++", "-O3", "-march=native", "-o", exe, os.path.join(HERE, "wick.cpp")], check=True)
    out = [np.array([L, L, 0, len(states), 0, len(polys)], np.int32).tobytes()]
    for p in polys:
        out.append(np.array([len(p)], np.int32).tobytes())
        for a, u in p:
            out += [np.array([float(a)]).tobytes(), np.array([len(u)] + [v for o in u for v in o], np.int32).tobytes()]
    out += [np.array([len(entries)], np.int32).tobytes(), np.asarray(entries, np.int32).tobytes()]
    for w, g in states:
        out += [np.array([w]).tobytes(), np.ascontiguousarray(g, float).tobytes()]
    with open(fn, "wb") as f:
        f.write(b"".join(out))
    subprocess.run([exe, fn, fn + ".out"], check=True)
    r = np.fromfile(fn + ".out")
    os.remove(fn); os.remove(fn + ".out")
    return r


def state(L=8):
    x, y = (z.ravel() for z in np.meshgrid(np.arange(L), np.arange(L), indexing="ij"))
    k, back = 2 * np.pi * np.arange(L) / L, (-np.arange(L)) % L
    def g():
        f = rng.random((L, L)); f = f + f.T
        f = f + f[back]; f = f + f[:, back]
        f = (f - f.min()) / (f.max() - f.min())
        return sum(f[a, b] * np.cos(k[a] * (x[:, None] - x) + k[b] * (y[:, None] - y)) / L**2 for a in range(L) for b in range(L))
    A, B = g(), g()
    t, w = np.polynomial.legendre.leggauss(6)
    out = []
    for c, ww in zip(t, w):
        b = np.arccos(c) / 2
        K = np.kron(np.array([[np.cos(b), -np.sin(b)], [np.sin(b), np.cos(b)]]), np.eye(L * L))
        M = np.zeros((2 * L * L,) * 2); M[:L * L, :L * L] = A; M[L * L:, L * L:] = B
        out.append((ww / 2, K @ M @ K.T))
    return out


BALLOT = [relax.ballot(m) for m in range(6)]


def moment(v):
    """The product whose mean is a basis moment (see words.cpp)."""
    sites = [((v[4 * j], v[4 * j + 1]), v[4 * j + 2], v[4 * j + 3]) for j in range(8) if v[4 * j + 2] or v[4 * j + 3]]
    pat, at, w, s = BALLOT[(sum(c == 1 for _, c, _ in sites) + sum(a == 1 for _, _, a in sites)) // 2][v[32]], 0, [], 1
    for p, c, _ in sites:
        if c == 1:
            w.append((*p, UP if pat >> at & 1 else DN, 1)); at += 1
        elif c == 2:
            w += [(*p, UP, 1), (*p, DN, 1)]
    for p, _, a in sites:
        if a == 1:
            down = pat >> at & 1; at += 1
            w.append((*p, DN if down else UP, 0)); s *= 1 if down else -1
        elif a == 2:
            w += [(*p, UP, 0), (*p, DN, 0)]
    return [(s, w)]


t0 = time.time()
q = dict(certify.DEFAULT, tp=-0.3)
P = relax.build(q)
names = P.words.names().tolist()
polys, entries, cut, used = [], [], [], set()
for b, A in zip(P.blocks, P.A):
    i, j, r = b.rows
    pick = np.sort(rng.permutation(b.kept)[:ONLY])
    base = len(polys)
    polys += b.polys
    entries.append(np.stack([base + i[pick], base + j[pick], r[pick, 0], r[pick, 1]], axis=1))
    cut.append(pick)
    used.update(A[pick].indices.tolist())
    if b.one:
        used.update(A[b.kept + 1:].indices.tolist())
        ones = base, b.n
# commutators: a sample of products whose equality closes
known = P.B.shape[1]
creators = np.array(names)[:known, 2:32:4].sum(axis=1)
which = np.nonzero((creators > 0) & (creators <= q["still"]))[0]
rows = [P.words.still(which, part) for part in range(3)]
bad = np.unique(np.concatenate([r[k < 0] for r, k, _ in rows]))
good = rng.permutation(np.setdiff1d(np.arange(len(which)), bad))[:400]
for r, k, _ in rows:
    used.update(k[np.isin(r, good)].tolist())
start = len(polys)
polys += [relax.commutator(moment(names[which[x]]), part) for x in good for part in range(3)]
entries.append(np.array([[-1, start + m, 0, 0] for m in range(3 * len(good))]))
entries.append(np.array([[-1, ones[0] + m, 0, 0] for m in range(ones[1])]))
used = np.array(sorted(used))
start = len(polys)
polys += [moment(names[m]) for m in used]
entries.append(np.array([[-1, start + m, 0, 0] for m in range(len(used))]))
print(f"{sum(map(len, cut))} entries, {len(good)} commutators, {len(used)} of {known} moments, {time.time() - t0:.0f}s", flush=True)
res = np.split(means(8, state(), polys, np.concatenate(entries)), np.cumsum([len(e) for e in entries])[:-1])
y = np.zeros(known)
y[used] = res[-1]
assert abs(y[0] - 1) < 1e-12
print(f"moments: largest {abs(y[1:]).max():.3f}, {(abs(res[-1]) < 1e-13).sum()} below 1e-13, {time.time() - t0:.0f}s")
worst = 0
for b, A, pick, g in zip(P.blocks, P.A, cut, res):
    d = A[pick] @ y - g
    spins = max((sum(1 for c in names[m][2:32:4] if c == 1) + sum(1 for c in names[m][3:32:4] if c == 1) for m in A[pick[:2000]].indices), default=0)
    print(f"{b.name:3s} {len(pick):6d} entries, up to {spins} unpaired spins, largest mean {abs(g).max():.3f}, largest error {abs(d).max():.1e}", flush=True)
    worst = max(worst, abs(d).max())
    if b.one:
        worst = max(worst, abs(A[b.kept + 1:] @ y - res[-2]).max())
direct = res[-3].reshape(-1, 3)
for part, (r, k, v) in enumerate(rows):
    table = np.bincount(r[k >= 0], v[k >= 0] * y[k[k >= 0]], minlength=len(which))[good]
    print(f"commutators with part {part} of H: largest mean {abs(direct[:, part]).max():.3f}, largest error {abs(table - direct[:, part]).max():.1e}")
    worst = max(worst, abs(table - direct[:, part]).max())
print(f"largest error {worst:.1e}, {time.time() - t0:.0f}s")
assert worst < 1e-12
