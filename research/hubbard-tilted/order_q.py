"""Charge and spin order from configurations saved with the features: order_q.py f.npz ... Structure factors per site on the momenta of the cell, N(q) of the electrons and Szz(q) along z, with errors from chains."""
import sys, numpy as np, hubbf as H
for f in sys.argv[1:]:
    z = np.load(f); X = z["xs"] if "xs" in z else z["x"]; L = X.shape[1]; lx, ly = {288: (12, 24), 144: (12, 12)}[L]; l = H.Lattice(lx, ly); k = H.momenta(lx, ly); ph = np.exp(1j * np.stack([l.x, l.y], 1) @ k.T); nc = len(z["x"])
    n = (X & 1) + (X >> 1) - 5 / 6; s = ((X & 1).astype(float) - (X >> 1)) / 2; out = []
    for name, a in (("charge", n), ("spin z", s)):
        S = (np.abs(a @ ph) ** 2 / L).reshape(-1, nc, L).mean(0); m, e = S.mean(0), S.std(0, ddof=1) / nc ** .5; o = np.argsort(-m)[:8]; q = (k / np.pi + 1) % 2 - 1; out.append(name + ": " + "  ".join(f"({q[i,0]:+.3f},{q[i,1]:+.3f}) {m[i]:.3f}({e[i]:.3f})" for i in o))
    print(f, len(X), "double occupancy", (X == 3).mean().round(5)); print("\n".join(out), flush=True)
