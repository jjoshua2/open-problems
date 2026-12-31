"""Energy of P psi, P the average over a group, from samples of |psi|^2: a random g carries them to the mixture sum_g |psi(gx)|^2, against which |P psi|^2 has a bounded weight.
proj.py state chains samples thin burn group seed ; group: comma list of  tx:STEP:COUNT  ty:STEP:COUNT  swap  rx  ry  flip, each optionally ending in - for the odd sum"""
import sys, time, itertools, numpy as np
from sym import Sym
S = Sym(sys.argv[1]); nc, ns, thin, burn = map(int, sys.argv[2:6]); gens = sys.argv[6].split(","); seed = int(sys.argv[7]) if len(sys.argv) > 7 else 1; L = S.L; idp = np.arange(L); G = [(idp, 0, 1., ())]
for w in gens:                                       # G <- cosets of the new generator times G
    odd = -1. if w.endswith("-") else 1.; w = w.rstrip("-"); k = w.split(":"); n = int(k[2]) if len(k) > 1 else 2; st = int(k[1]) if len(k) > 1 else 0
    el = [dict(tx=lambda: (S.perm(st * j, 0), 0), ty=lambda: (S.perm(0, st * j), 0), swap=lambda: (S.perm(0, 0, 4 * j), 0), rx=lambda: (S.perm(0, 0, j), 0), ry=lambda: (S.perm(0, 0, 2 * j), 0), flip=lambda: (idp, j))[k[0]]() for j in range(n)]
    G = [(p[q], f ^ f2, c * odd ** j, lab + (j,)) for j, (p, f) in enumerate(el) for q, f2, c, lab in G]
t = time.time(); X = S.sample(nc, burn, ns, thin, seed); nG = len(G); V = np.zeros((nG, ns, nc)); E = V.copy(); xx = X.reshape(-1, L)
for i, (p, f, c, lab) in enumerate(G):
    q, sg = S.apply(p, f, xx); l, s, e = S.psi(q); V[i] = (c * sg * s).reshape(ns, nc); E[i] = e.reshape(ns, nc); V[i] *= 1; L0 = l.reshape(ns, nc); 
    if i == 0: B = L0.copy()
    V[i] *= np.exp(L0 - B)
    if i == 0: print("one element", round(time.time() - t, 1), "s, group", nG, flush=True)
def en(m):
    v, e = V[m], E[m]; q = (v ** 2).sum(0); a = v.sum(0); eb = (v ** 2 * e).sum(0) / q; w = a ** 2 / q / len(m); ew = a * (v * e).sum(0) / q / len(m); return eb, w, ew
def rep(name, m):
    eb, w, ew = en(m); J = lambda k: (eb[:, k].mean(), ew[:, k].sum() / w[:, k].sum()); al = np.arange(nc); a0, a1 = J(al); jk = np.array([J(np.setdiff1d(al, al[b::16])) for b in range(16)]); d = jk[:, 1] - jk[:, 0]; se = lambda z: np.sqrt(15 / 16 * ((z - z.mean()) ** 2).sum())
    vr = (w * (np.where(w > 0, ew / np.maximum(w, 1e-300), 0) - a1) ** 2).sum() / w.sum() / L; print(f"{name:26s} |G| {len(m):3d}  E0 {a0/L:.5f}({se(jk[:,0])/L:.5f})  EP {a1/L:.5f}({se(jk[:,1])/L:.5f})  gain {(a0-a1)/L:.5f}({se(d)/L:.5f})  norm {w.mean():.3f}  var/L {eb.var()/L:.4f} -> {vr:.4f}", flush=True)
labs = [g[3] for g in G]; sub = [[i for i, l in enumerate(labs) if all(b or not z for z, b in zip(l, keep))] for keep in itertools.product((0, 1), repeat=len(gens))]
for keep, m in zip(itertools.product((0, 1), repeat=len(gens)), sub):
    if len(m) > 1: rep("+".join(w for w, b in zip(gens, keep) if b), m)
print("t", round(time.time() - t, 1))
