"""usage: analyze.py rs file.bin [...]  Weighted energy per electron, error from 48 walkers, Hill index (k = sqrt(n))."""
import sys, json, numpy as np
LISTED = {1: (1.1203575, 3.5e-6), 2: (0.11085, 1e-6), 5: (-0.0664225, 5e-7)}
def hill(x, k):
    y = np.sort(np.abs(x - np.median(x)))[::-1]
    return float(1 / np.log(y[:k] / y[k]).mean())
def one(f, rs):
    a = np.fromfile(f).reshape(-1, 48, 2); e, w = a[..., 0], a[..., 1]
    E = (e * w).sum() / w.sum()
    r = ((e - E) * w).sum(0); se = np.sqrt((r**2).sum() * 48 / 47) / w.sum()
    h = len(a) // 2; halves = [(e[:h]*w[:h]).sum()/w[:h].sum()/7, (e[h:]*w[h:]).sum()/w[h:].sum()/7]
    x, ww = e.ravel(), w.ravel()
    rng = np.random.default_rng(0); s = x[rng.choice(len(x), len(x), p=ww / ww.sum())]
    k = int(np.sqrt(len(x))); L, ls = LISTED[rs]
    return dict(file=f, n=len(x), E=E/7, se=se/7, var_N=float(((e-E)**2*w).sum()/w.sum()/7),
                hill=hill(s, k), hill_raw=hill(x, k), gap_uHa=(E/7-L)*1e6, z=(L-E/7)/np.hypot(se/7, ls), halves=halves)
if __name__ == '__main__':
    rs = int(sys.argv[1])
    for f in sys.argv[2:]: print(json.dumps(one(f, rs)))
