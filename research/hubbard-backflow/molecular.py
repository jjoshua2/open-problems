"""Spin profile from the charge profile by a diluted molecular field: 2 M_i / (n_i - 2 D_i) = tanh(K w_i <M>_nn), w_i = 1 or n_i. molecular.py fit files... | molecular.py K w files..."""
import sys, numpy as np, oana
from scipy.optimize import minimize_scalar
def rows(d):
    lam, lx, ly = d["lam"], d["lx"], d["ly"]; f = lambda k: d[k].reshape(len(d[k]), lx, ly).mean(1); return lam, f("n"), f("D")
def solve(n, D, K, w, it=4000):
    if w in ("p", "ps"):                                       # p_i = 2 M_i / (n_i - 2 D_i) is the polarisation of the singly occupied part: p = tanh(K n <p>_nn)
        s = n - 2 * D; q = .7 * np.ones(len(n))
        for _ in range(it): b = np.concatenate([[-q[0]], q, [q[-1]]]); q = .5 * q + .5 * np.tanh(K * (n if w == "p" else s) * (2 * q + b[:-2] + b[2:]) / 4)
        return s * q / 2
    """n, D over one half period of the spin (first half of the charge period, 0 = next to the wall); returns M > 0"""
    s = n - 2 * D; K = K / s.mean() if w == "ns" else K; m = .3 * np.ones(len(n))
    for _ in range(it): b = np.concatenate([[-m[0]], m, [m[-1]]]); h = (2 * m + b[:-2] + b[2:]) / 4; m = .5 * m + .25 * s * np.tanh(K * (n if w[0] == "n" else 1) * h)
    return m
def local(n, D, m, k=2.61, site=False):
    """M_i from the measured moments of its neighbours; site: wall on the first row instead of next to it"""
    s = n - 2 * D; b = np.concatenate([[-m[1] if site else -m[0]], m, [m[-2] if site else m[-1]]]); w = np.array([1] + [2] * (len(n) - 2) + [1]) if site else np.ones(len(n)); return s / 2 * np.tanh(k * n * (2 * m + b[:-2] + b[2:]) / 4 / ((w * s).sum() / w.sum()))
def rel(q, m): return np.sqrt(((q - m) ** 2).mean() / (m ** 2).mean())
def data(f):
    d = oana.load(f); lam = d["lam"]; c, ce = oana.cprof(d); D, _ = oana.jack(lambda q: oana.fold(q.reshape(d["lx"], d["ly"]).mean(0), lam), d["D"]); m, me = oana.mprof(d); return 1 - c[: lam // 2], D[: lam // 2], m, me
if __name__ == "__main__":
    np.set_printoptions(precision=4, suppress=True)
    if sys.argv[1] == "local":
        for f in sys.argv[2:]: n, D, m, e = data(f); q = local(n, D, m); r = minimize_scalar(lambda k: rel(local(n, D, m, k), m), bounds=(1.5, 4), method="bounded"); print(f"{f:26s} M {m} local rule {q} rms {rel(q, m):.3f}  noise {np.sqrt((e ** 2).mean() / (m ** 2).mean()):.3f} | best k {r.x:.3f} rms {r.fun:.3f}")
    elif sys.argv[1] == "fit":
        X = [data(f) for f in sys.argv[2:]]
        for w in ("n", "1", "ns", "p"): g = lambda K: sum((((solve(n, D, K, w) - m) / m.mean()) ** 2).mean() for n, D, m, _ in X); r = minimize_scalar(g, bounds=(1.02, 6), method="bounded"); print("weight", w, "K", round(r.x, 4), "rms", np.sqrt(r.fun / len(X)).round(4)); [print("  ", f, "M", m, "+-", e, "rule", solve(n, D, r.x, w)) for f, (n, D, m, e) in zip(sys.argv[2:], X)]
    else:
        K = float(sys.argv[1])
        for f in sys.argv[3:]: n, D, m, e = data(f); q = solve(n, D, K, sys.argv[2]); print(f, "holes", 1 - n, "D", D, "\n   M", m, "+-", e, "\n   rule", q, "rms/mean", np.sqrt(((q - m) ** 2).mean()).round(4), (np.sqrt(((q - m) ** 2).mean()) / np.sqrt((m ** 2).mean())).round(3))
