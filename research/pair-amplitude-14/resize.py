"""Carry a state of ../gas-pair-amplitude to another number of electrons: every number is a smooth function of |G|, read off at the new reciprocal vectors.
python resize.py in.txt N_in out.txt N_out qJ qB qS qT q3 [factor for all numbers]

Pair functions and backflow are interpolated as k^2 u(k) and k y(k), which stay finite at small k; everything else as it is.  Values beyond the table are held at its ends, or dropped
at large k for u and y.  Lifts belong to one Fermi surface, so they are left out: they start from zero."""
import itertools, sys, numpy as np
a, n1, out, n2 = sys.argv[1], int(sys.argv[2]), sys.argv[3], int(sys.argv[4]); q = dict(zip(("U", "Y", "S", "T", "3v"), map(int, sys.argv[5:10]))); q["3a"] = q["3v"]; f = float(sys.argv[10]) if len(sys.argv) > 10 else 1.
def stars(N):
    """|G| of the stars, in the order of the engine, and their |G|^2 in units of (2 pi / L)^2"""
    s = sorted({(sum(v * v for v in g), tuple(sorted(map(abs, g), reverse=True))) for g in itertools.product(range(-8, 9), repeat=3) if any(g) and sum(v * v for v in g) <= 64}); m = np.array([x for x, _ in s]); return 2 * np.pi / np.cbrt(4 * np.pi * N / 3) * np.sqrt(m), m
k1, k2, m2 = stars(n1)[0], *stars(n2); rows = [r.split() for r in open(a) if r[0] != "#"]; res = [f"# {n2 // 2} {n2 // 2} from {n1} electrons"]; pw = dict(U=2, Y=1)
def curve(k, v, x, drop): k = np.round(k, 9); u = np.unique(k); return np.interp(x, u, [np.mean(v[k == t]) for t in u], right=0. if drop else None)
for g in ("U", "Y", "S", "T"):
    for t in "01":
        r = [(int(x[2]), float(x[3])) for x in rows if x[0] == g and x[1] == t]; p = pw.get(g, 0)
        if not r: continue
        i = np.array([x for x, _ in r]); v = np.array([x for _, x in r]) * k1[i]**p; new = np.flatnonzero(m2 <= q[g]); y = curve(k1[i], v, k2[new], g in "UY") / k2[new]**p
        res += [f"{g} {t} {j} {f * z:.12g}" for j, z in zip(new, y)]
for g in ("3v", "3a"):
    r = {}
    for x in rows:
        if x[0] == g: r[int(x[1]), int(x[2])] = r[int(x[2]), int(x[1])] = float(x[3])
    ns = max(b % 100 for b, _ in r) + 1; new = np.flatnonzero(m2 <= q[g]); full = np.zeros((2, 2, len(new), len(new)))
    for s, t in itertools.product((0, 1), repeat=2):
        M = np.array([[r.get((100 * s + i, 100 * t + j), 0.) for j in range(ns)] for i in range(ns)]); M = np.array([curve(k1[:ns], c, k2[new], False) for c in M.T]).T; full[s, t] = np.array([curve(k1[:ns], c, k2[new], False) for c in M])
    # an off-diagonal number of the file counts both orders
    res += [f"{g} {100 * s + i} {100 * t + j} {f * full[s, t, i, j]:.12g}" for s, i in itertools.product((0, 1), range(len(new))) for t, j in itertools.product((0, 1), range(len(new))) if (t, j) >= (s, i)]
open(out, "w").write("\n".join(res) + "\n"); print(len(res) - 1, "numbers")
