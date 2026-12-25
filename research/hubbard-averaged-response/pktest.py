"""package against the research engine: local energy of P psi by explicit hops. pktest.py state package GENS LX LY"""
import sys, numpy as np, importlib.util
from sym import Sym; from projfit import elements
st, pk, gens = sys.argv[1:4]; X_, Y_ = map(int, sys.argv[4:6]); S = Sym(st); G = elements(S, gens); L = S.L; sp = importlib.util.spec_from_file_location("hs", pk + "/host_state.py"); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); f = m.build(pk + "/state.npz")
l = S.g.lat; q = np.arange(L) if (S.g.lx, S.g.ly) == (X_, Y_) else l.y * Y_ + l.x; X = S.d["x"][:12].astype(np.int8); a = b = 0; l0 = S.psi(X, False)[0]; z = np.load(pk + "/state.npz"); nn = z["nn"].reshape(L, 4); dg = z["dg"].reshape(L, 4); t2 = float(z["t2"]); U = float(z["U"])
for p, fl, c, _ in G: y, sg = S.apply(p, fl, X); lp, s, e = S.psi(y); a = a + c * sg * s * np.exp(lp - l0); b = b + c * sg * s * np.exp(lp - l0) * e
def bits(c): return np.concatenate([(c >> 1) & 1, c & 1], 1).astype(np.int8)
Xl = np.empty_like(X); Xl[:, q] = X
for k in range(6):
    c = Xl[k]; Y, sg = [], []
    for i in range(L):
        for nb, t in ((nn, 1.0), (dg, t2)):
            for j in nb[i]:
                for bit in (1, 2):
                    if c[i] & bit and not c[j] & bit: y = c.copy(); y[i] ^= bit; y[j] ^= bit; lo, hi = min(i, j), max(i, j); Y.append(y); sg.append(t * (-1) ** int(((c[lo + 1:hi] & bit) > 0).sum()))
    w0 = f(bits(c[None]))[0]; w = f(bits(np.array(Y))); e = U * (c == 3).sum() - (np.array(sg) * np.exp(w - w0)).real.sum(); print("local energy by hops", e / L, "engine", b[k] / a[k] / L)
