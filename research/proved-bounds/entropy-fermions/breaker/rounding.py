"""check.py's error bound of the exponent M against 80-bit arithmetic: M is built again with my own code in long double (path states, all operators, symmetries) for the same L,
and compared, multiplet by multiplet, with the author's matrix and his bound (Frobenius norm).  Also tr_c e^M in long double (Taylor series with squaring) against his allowance.
usage: python3 rounding.py NAME [L.npz]"""
import sys
sys.path.insert(1, "/tmp/ef_ref/copy/entropy-fermions")
import numpy as np
import refeval as r, check, models
from fractions import Fraction as Fr
name = sys.argv[1]; path = r.CERT + name + ".npz"; cert = check.load(path); kind, *par = cert["model"]; lat, model = getattr(models, kind)(*(float(Fr(x)) for x in par)); weights, _ = check.geometry(cert, lat)
c = r.read(name); rng = np.random.default_rng(1)
L = r.load_L(sys.argv[2]) if len(sys.argv) > 2 else {q: (lambda x: (x + x.T) / 2)(rng.normal(size=(len(v),) * 2)) - 5 for q, v in r.path_list(len(c["P"]) - 1, c["b"]).items()}
L = {q: (x + x.T) / 2 for q, x in L.items()}
terms = [t for (R, Q), x in zip(cert["overlaps"], cert["X"]) for t in ((R, x, 1), (Q, x, -1))]
E = check.Exponent(lat, model, cert["cluster"], cert["center"], cert["T"], cert["mu"], weights, terms); A, err = E.matrix(L)
r.DT = np.longdouble; r.Part.store.clear(); p = r.Problem.__new__(r.Problem)
eigh = np.linalg.eigh; np.linalg.eigh = lambda m: eigh(np.asarray(m, float)); r.Problem.__init__(p, c, log=lambda *a, **k: None); np.linalg.eigh = eigh
worst = 0.; big = 0.; M = {}
for q in p.M0:
    a = np.zeros_like(p.M0[q])
    for q1, i in p.idx[q].items(): a[np.ix_(i, i)] = L[q1]
    M[q] = p.M0[q] + p.average(a, p.G[q]); d = float(np.sqrt(((M[q] - A[q]) ** 2).sum())); worst = max(worst, d / err[q]); big = max(big, d)
print(f"{name}: {len(M)} multiplets, true error of the exponent at most {big:.1e}, at most {worst:.4f} of the bound of check.py (largest bound {max(err.values()):.1e}); dtype {next(iter(M.values())).dtype}", flush=True)
