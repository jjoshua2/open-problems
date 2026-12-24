"""package against the research engine: ratios of P psi and the local energy by explicit hops"""
import sys, numpy as np, importlib.util
from sym import Sym; from projfit import elements
st, pk, gens = sys.argv[1:4]; S = Sym(st); G = elements(S, gens); L = S.L; sp = importlib.util.spec_from_file_location("hs", pk + "/host_state.py"); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); f = m.build(pk + "/state.npz")
X = S.d["x"][:12].astype(np.int8); bits = lambda c: np.concatenate([(c >> 1) & 1, c & 1], 1).astype(np.int8); a = 0; b = 0
for p, fl, c, _ in G: q, sg = S.apply(p, fl, X); l, s, e = S.psi(q); a = a + c * sg * s * np.exp(l - S.psi(X, False)[0]); b = b + c * sg * s * np.exp(l - S.psi(X, False)[0]) * e
z = f(bits(X)); r = np.log(np.abs(a)) + S.psi(X, False)[0]; sgn = np.where(z.imag > 1, -1, 1) * np.sign(a); print("log |P psi| differs from the engine by a constant up to", np.ptp(z.real - r), "relative sign constant", abs(sgn.sum()) == len(sgn))
nn = S.g.nn
for k in range(3):
    c = X[k]; Y, sg = [], []
    for i in range(L):
        for j in nn[i]:
            for bit in (1, 2):
                if c[i] & bit and not c[j] & bit: y = c.copy(); y[i] ^= bit; y[j] ^= bit; lo, hi = min(i, j), max(i, j); Y.append(y); sg.append((-1) ** int(((c[lo + 1:hi] & bit) > 0).sum()))
    w = f(bits(np.array(Y))); e = S.st.U * (c == 3).sum() - (np.array(sg) * np.exp(w - z[k])).real.sum(); print("local energy by hops", e / L, "engine", b[k] / a[k] / L)
