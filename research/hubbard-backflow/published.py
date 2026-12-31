"""The moment rule against published profiles: U = 8, 1/8 holes, period 8 (Zheng et al., Science 358, 1155 (2017), Fig. 4, read off to two digits). Rows from the wall to the middle, both halves of a domain averaged.
Double occupancy isn't given there; it is taken from our 6x32 state as a function of the local density."""
import numpy as np, molecular as mo
from scipy.optimize import minimize_scalar
K = 2.61; dn, Dn = np.array([.0592, .1001, .1497, .191]), np.array([.0464, .0457, .0409, .0378]); dbl = lambda x: np.polyval(np.polyfit(dn, Dn, 1), x)
DATA = {"DMRG": ([.175, .155, .11, .07], [.035, .12, .205, .26]), "DMET": ([.24, .16, .07, .03], [.07, .21, .32, .36]), "AFQMC": ([.15, .135, .115, .105], [.03, .085, .165, .20])}
SITE = {"iPEPS": ([.18, .17, .125, .085, .06], [0, .095, .185, .265, .29])}       # wall on a site: M = 0 there, mirror symmetric about the last row
def site(n, D, K, it=20000):
    s = n - 2 * D; w = np.array([1] + [2] * (len(n) - 2) + [1]); sm = (w * s).sum() / w.sum(); m = np.r_[0, .3 * np.ones(len(n) - 1)]
    for _ in range(it): b = np.r_[-m[1], m, m[-2]]; m = .5 * m + .25 * s * np.tanh(K / sm * n * (2 * m + b[:-2] + b[2:]) / 4); m[0] = 0
    return m
if __name__ == "__main__":
    np.set_printoptions(precision=3, suppress=True)
    for data, f in ((DATA, lambda n, D, K: mo.solve(n, D, K, "ns")), (SITE, site)):
        for k, (d, m) in data.items():
            d, m = map(np.array, (d, m)); n = 1 - d; D = dbl(d); r = f(n, D, K); e = lambda q: np.sqrt(((q - m) ** 2).mean() / (m ** 2).mean()); b = minimize_scalar(lambda x: e(f(n, D, x)), bounds=(1.5, 4), method="bounded"); print(f"{k:6s} holes {d} M {m}  rule {r}  rms {e(r):.3f} | best k {b.x:.3f} rms {b.fun:.3f}", f(n, D, b.x))
    print("\nsame data, a plain sine with a free amplitude (also one number):")
    for k, (d, m) in {**DATA, "ours 6x16": ([.187, .153, .099, .061], [.0489, .1506, .2484, .3049]), "ours 6x32": ([.191, .150, .100, .059], [.0453, .1511, .2488, .3062]), "ours U=12": ([.179, .152, .105, .065], [.0507, .1492, .2527, .316])}.items(): m = np.array(m); q = np.sin(np.pi * (np.arange(4) + .5) / 8); a = (q @ m) / (q @ q); print(f"{k:10s} rms {np.sqrt(((a * q - m) ** 2).mean() / (m ** 2).mean()):.3f}")
    m = np.array(SITE["iPEPS"][1]); q = np.sin(np.pi * np.arange(5) / 8); a = (q @ m) / (q @ q); print(f"iPEPS      rms {np.sqrt(((a * q - m) ** 2).mean() / (m ** 2).mean()):.3f}")
    print("\nlocal form, k = 2.61:")
    for data, st in ((DATA, False), (SITE, True)):
        for k, (d, m) in data.items(): d, m = map(np.array, (d, m)); q = mo.local(1 - d, dbl(d), m, site=st); print(f"{k:6s} M {m} rule {q} rms {mo.rel(q, m):.3f}")
