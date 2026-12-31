"""Three facts the proofs rest on, tested numerically: the bound 28 for coefficients of four pairs, the Ehlich-Zeller inequality for
half-integer frequencies up to 6.5 in two variables, and the inequality p >= bilinear interpolation - h^2/8 (max p_xx + max p_yy)."""
import itertools
import numpy as np


def matchings(s):
    if not s:
        yield ()
    for i in range(1, len(s)):
        for r in matchings(s[1:i] + s[i + 1:]):
            yield ((s[0], s[i]),) + r


def loops(a, b):
    p = list(range(8))
    def f(x):
        while p[x] != x: x = p[x]
        return x
    for x, y in a + b: p[f(x)] = f(y)
    return len({f(x) for x in range(8)})


M = list(matchings(tuple(range(8))))
G = np.array([[3.0**loops(a, b) for b in M] for a in M]); w = np.linalg.eigvalsh(G)
print("matchings", len(M), "eigenvalues", {int(round(x)): int((np.round(w) == round(x)).sum()) for x in w}, "bound sqrt(105) 81 / least nonzero = %.3f" % (105**.5 * 81 / min(x for x in w if x > 1)))
P = np.linalg.pinv(G, rcond=1e-10)
print("sharper bound: 81 x largest absolute row sum of the pseudo-inverse = %.3f" % (81 * abs(P).sum(1).max()))
rng = np.random.default_rng(1); ratio = 0; worst = 9
for trial in range(45):
    half = rng.integers(0, 2, 2)                                      # the frequencies of v'Mv between two operators; here: a mixture as in the proof
    f = np.array(list(itertools.product(np.arange(-6.5, 7, .5), repeat=2))); keep = (f[:, 0] > 0) | ((f[:, 0] == 0) & (f[:, 1] >= 0)); f = f[keep]
    if trial % 2: f = f[abs(f).max(1) >= 6]
    a, b = rng.normal(size=(2, len(f)))
    if trial % 3 == 0:                                                # nearly extremal: one pure wave, shifted by half a grid step
        a[:] = b[:] = 0; k = rng.integers(len(f)); a[k] = 1; t = f[k] @ np.array([np.pi / 48, np.pi / 48]); a[k], b[k] = np.cos(t), np.sin(t)
    def p(x, y, dx=0, dy=0):
        ph = np.multiply.outer(x, f[:, 0]) + np.multiply.outer(y, f[:, 1]); z = (a - 1j * b) * (1j * f[:, 0])**dx * (1j * f[:, 1])**dy
        return (np.exp(1j * ph) @ z).real
    g = np.arange(96) * 2 * np.pi / 48; X, Y = np.meshgrid(g, g, indexing="ij"); grid = abs(p(X, Y)).max()
    s = rng.uniform(0, 4 * np.pi, (2, 600)); top = abs(p(*s)).max()
    for d in (np.pi / 48,): top = max(top, abs(p(X + d, Y + d)).max())
    ratio = max(ratio, top / (grid / np.cos(6.5 * np.pi / 48)**2))
    if trial < 12:
        h = 2 * np.pi / 48; fine = np.arange(160) * 4 * np.pi / 160; U, V = np.meshgrid(fine, fine, indexing="ij")
        kx, ky = max(0, p(U, V, 2, 0).max()), max(0, p(U, V, 0, 2).max())
        x, y = s; i, j = np.floor(x / h), np.floor(y / h); u, v = x / h - i, y / h - j
        inter = (1 - u) * (1 - v) * p(i * h, j * h) + u * (1 - v) * p((i + 1) * h, j * h) + (1 - u) * v * p(i * h, (j + 1) * h) + u * v * p((i + 1) * h, (j + 1) * h)
        worst = min(worst, ((p(x, y) - inter) / (h * h / 8 * (kx + ky))).min())
print("Ehlich-Zeller: largest |p| found over its bound %.4f (must stay below 1)" % ratio)
print("interpolation: least (p - bilinear) / (h^2/8 (max p_xx + max p_yy)) = %.4f (must stay above -1)" % worst)
