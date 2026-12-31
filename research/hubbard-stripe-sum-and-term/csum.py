"""Samples of psi1 = psi0 (c0 + C.f) with the numbers of all six stripe positions: csum.py state.npz out.npz minutes chains burn seed hops
For position s, over D = sqrt(sum_s psi1(T_s x)^2): a[n,s,k] = psi0(T_s x) g_k(T_s x) / D, b the same with H on psi0 g_k; g = response classes, 1, E0 - Ep.  H on E0 psi0 from a random part of the hops, chosen with p ~ |psi0(T_s x) V|."""
import sys, time, ctypes, os, numpy as np, ppf, prf, factor, hubbf as H
sys.path.insert(1, '/home/user/rt2'); import lfit
from sym import Sym
lib = ctypes.CDLL(os.path.abspath("libhops.so")); P = H.P
S = Sym(sys.argv[1]); s, d = S.st, S.d; out, mins, nc, burn, seed, KS = sys.argv[2], float(sys.argv[3]), *map(int, sys.argv[4:8]); G = np.random.default_rng(seed); L = S.L; R = S.R; C, c0 = S.C, S.c0; T = s.geo.lam
lab, n = lfit.groups(1, R.ncl, ch=lfit.NM, iso=False); lab = lab.reshape(R.ncl, 6, 128)[:, :R.nsh].ravel(); M = np.zeros((len(lab), n)); k = lab >= 0; M[np.flatnonzero(k), lab[k]] = 1
def E0(X, V=None): X = np.ascontiguousarray(X, np.int8); g = np.zeros((len(X), 8)); l = np.zeros(len(X)); sg = np.zeros(len(X), np.int32); p = s.b.pars(); bad = lib.pgroups(ctypes.byref(p), P(s.F), len(X), P(X), P(g), P(l), P(sg), P(V)); assert not bad; return g.sum(1) + s.U * (X == 3).sum(1)
def hops(Y, z0, pick):
    a_, rest = np.divmod(pick, 8); far, i_ = np.divmod(a_, L); d_, bit = np.divmod(rest, 2); j_ = np.stack([s.geo.nn, s.b.dg if s.b.t2 else s.geo.nn])[far, i_, d_]; Y = Y[z0].copy(); m = np.arange(len(pick)); Y[m, i_] ^= (bit + 1).astype(np.int8); Y[m, j_] ^= (bit + 1).astype(np.int8); return Y
x = np.tile(d["x"], (nc // len(d["x"]) + 1, 1))[:nc].astype(np.int8).copy(); r = H.seeds(nc, seed); t = time.time(); R.run(C, c0, x, r, burn=burn, ns=0, eloc=False); print("burn-in", round(time.time() - t, 1), flush=True); A, B, XS = [], [], []; it = 0; med = None; t = time.time(); PRM = [S.perm(0, j) for j in range(T)]
while it == 0 or time.time() - t < 60 * mins:
    R.run(C, c0, x, r, burn=4, ns=0, eloc=False); Q = []; F = []; Vs = np.zeros((nc, T, 16 * L)); v = np.zeros((nc, T)); phi = v.copy(); e0 = v.copy(); f_, h_ = [], []; ee = v.copy()
    for j in range(T):
        q, sg = S.apply(PRM[j], 0, x); Q.append(q); f, h, e, l, sn = R.feat(q); l0 = l if j == 0 else l0; V = np.zeros((nc, 16 * L)); e0[:, j] = E0(q, V); dm = abs((e0[:, j] - e) * np.exp(l - l0 if j else 0 * l)).max(); assert dm < .02, dm; Vs[:, j] = V; l0 = l if j == 0 else l0; v[:, j] = sg * sn * np.exp(l - l0); phi[:, j] = c0 + f @ C; f_.append(f @ M); h_.append(h @ M); ee[:, j] = e
    if med is None: med = Ep = np.median(e0[:, 0])
    D = np.sqrt(((v * phi) ** 2).sum(1)); w = v / D[:, None]; Z = (abs(w)[:, :, None] * abs(Vs)).reshape(nc, -1); nz = Z > 0; pr = np.where(nz, .05, 0) * Z.mean(1, keepdims=True) / np.maximum(nz.mean(1, keepdims=True), 1e-9) + Z; pr /= pr.max(1, keepdims=True); lo, hi = np.zeros((nc, 1)), np.full((nc, 1), 1e4)
    for _ in range(50): mid = (lo + hi) / 2; big = np.minimum(1, mid * pr).sum(1, keepdims=True) > KS; hi = np.where(big, mid, hi); lo = np.where(big, lo, mid)
    pr = np.minimum(1, hi * pr); z0, pk = np.nonzero(G.random(pr.shape) < pr); sh, mv = np.divmod(pk, 16 * L); ey = E0(hops(np.array(Q), (sh, z0), mv) if False else hops(np.array(Q).transpose(1, 0, 2).reshape(nc * T, L), z0 * T + sh, mv))
    doc = np.array([s.U * (q == 3).sum(1) for q in Q]).T; hE = med * (ee - doc) + doc * e0; np.add.at(hE, (z0, sh), Vs[z0, sh, mv] / pr[z0, pk] * (ey - med))
    if os.environ.get("TEST"):
        for j in (0, 1): tb = factor.table(s, Q[j][:3]); print("exact", [round((tb[2][q] * tb[0][q] + tb[3][q][0] @ tb[3][q][1]) / L ** 2, 5) for q in range(3)], "here", np.round(hE[:3, j] / L ** 2, 5), "hops", len(pk) / nc, "of", nz.sum() / nc)
    XS.append(x.copy()); A.append((np.concatenate([np.stack(f_, 1), np.ones((nc, T, 1)), (e0 - Ep)[:, :, None]], 2) * w[:, :, None]).astype(np.float32)); B.append((np.concatenate([np.stack(h_, 1), ee[:, :, None], (hE - Ep * ee)[:, :, None]], 2) * w[:, :, None]).astype(np.float32)); it += 1
    print(it, round(time.time() - t, 1), "parent", ee[:, 0].mean() / L, flush=True); np.savez(out + ".tmp.npz", a=np.concatenate(A), b=np.concatenate(B), ch=np.tile(np.arange(nc), it) + 1000 * seed, L=L, Ep=Ep, C=C, c0=c0, lab=lab, x=x, xs=np.concatenate(XS)); os.replace(out + ".tmp.npz", out)
