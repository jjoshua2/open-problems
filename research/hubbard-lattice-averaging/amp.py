"""Overlaps <v_g> and energies E_g = <v_g e>/<v_g> for all g, with e of the unmoved sample only (H on the other factor): amp.py state chains samples thin burn seed"""
import sys, time, numpy as np
from sym import Sym
S = Sym(sys.argv[1]); nc, ns, thin, burn, seed = map(int, sys.argv[2:7]); L = S.L; t = time.time(); X = S.sample(nc, burn, ns, thin, seed); x = X.reshape(-1, L); print("sampled", round(time.time() - t, 1)); l0, s0, e0 = S.psi(x); print("energies", round(time.time() - t, 1), "E", e0.mean() / L, e0.reshape(ns, nc).mean(0).std() / nc ** .5 / L, "var/L", e0.var() / L, flush=True)
pts = {"1": 0, "swap": 4} if S.g.lx == S.g.ly else {"1": 0}; out = {}
for nm, a in pts.items():
    for dy in range(S.g.ly):
        q, sg = S.apply(S.perm(0, dy, a), 0, x); l, s, _ = S.psi(q, eloc=False); v = sg * s * s0 * np.exp(l - l0); out[f"{nm}|{dy}"] = v; d = v * (e0 - e0.mean()) / v.mean(); print(f"{nm:5s} T0,{dy:<2d} overlap {v.mean():8.4f} +- {v.reshape(ns, nc).mean(0).std() / nc ** .5:.4f}  dE/L {d.mean() / L:9.5f} +- {d.reshape(ns, nc).mean(0).std() / nc ** .5 / L:.5f}", flush=True)
np.savez(sys.argv[7] if len(sys.argv) > 7 else "/tmp/amp.npz", e0=e0, **out); print("t", round(time.time() - t, 1))
