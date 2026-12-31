"""pairlong.terms on 4x4 with 2+2 electrons in a paired state, against the operators written out on every configuration (bonds with distinct down sites, up sites at least one row apart)."""
import numpy as np, pairlong
src = open("test_ppf.py").read(); exec(src[:src.index("psi = np.array")])
psi = np.array([amp(c) for c in conf]); w = psi ** 2 / (psi @ psi); l = g.lat; a = np.repeat(np.arange(L), 4); b2 = g.nn.ravel(); sg = np.tile([-1, -1, 1, 1.], L); far = np.abs((l.y[a][None] - l.y[a][:, None] + 2) % 4 - 2) >= 1; vec = []
def ann(bb, s): return (bb ^ (1 << s), (-1) ** bin(bb & ((1 << s) - 1)).count("1")) if bb >> s & 1 else (None, 0)
for p in range(4 * L):
    out = {}
    for z, bb in enumerate(map(int, bits)):
        c1, s1 = ann(bb, int(a[p])); c2, s2 = ann(c1, L + int(b2[p])) if s1 else (None, 0)
        if s2: out[c2] = s1 * s2 * psi[z]
    vec.append(out)
ex = np.zeros(2)
for p, r in zip(*np.nonzero(far & (b2[:, None] != b2[None]))): v = sum(x * vec[r].get(k, 0) for k, x in vec[p].items()); ex += v * sg[p] * sg[r], v
ex *= 2 / far.sum() / (psi @ psi); Z = np.array([[w @ q for q in pairlong.terms(st, conf, np.random.default_rng(q0), 24, 1)] for q0 in range(24)]); m, s = Z.mean(0), Z.std(0, ddof=1) / len(Z) ** .5
print("exact", ex, "sampled", m, "+-", s); check("difference in standard errors", np.abs((m - ex) / s).max(), 3.5); check("noise relative to the d-wave value", s[0] / abs(ex[0]), .3); print("ALL OK" if ok else "FAILED"); sys.exit(not ok)
