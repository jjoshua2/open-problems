"""Two-body response fitted for the projected state: P psi0 (c0 + c.f) stays linear in c, with features sum_g v_g f(gx) / sum_g v_g.
projfit.py collect state.npz out.npz chains samples thin burn seed GENS     samples of psi0, projected features for: no projection, first generator, all
projfit.py fit out.npz ...                                              held-out energies; projfit.py save state.npz OUT.npz reg key out.npz ... """
import sys, time, numpy as np, ppf, prf, lfit, hubbf as H
SPEC = dict(ch=lfit.NM); REG = [.03, .1, .3, 1, 3]
def elements(S, gens):
    idp = np.arange(S.L); G = [(idp, 0, 1., ())]
    for w in gens.split(","):
        odd = -1. if w.endswith("-") else 1.; k = w.rstrip("-").split(":"); n = int(k[2]) if len(k) > 1 else 2; st = int(k[1]) if len(k) > 1 else 0
        el = [(S.perm(0, st * j) if k[0] == "ty" else S.perm(st * j, 0) if k[0] == "tx" else S.perm(0, 0, dict(swap=4, rx=1, ry=2).get(k[0], 0) * j), j if k[0] == "flip" else 0) for j in range(n)]
        G = [(p[q], f ^ f2, c * odd ** j, lab + (j,)) for j, (p, f) in enumerate(el) for q, f2, c, lab in G]
    return G
def labels(R): lab, n = lfit.groups(1, R.ncl, **SPEC); return lab.reshape(R.ncl, 6, 128)[:, :R.nsh].ravel(), n
def collect(path, out, nc, ns, thin, burn, seed, gens):
    from sym import Sym
    S = Sym(path); S.R = None; R = prf.Resp(S.st); lab, n = labels(R); X = S.sample(nc, burn, ns, thin, seed).reshape(-1, S.L); M = np.zeros((len(lab), n)); k = lab >= 0; M[np.flatnonzero(k), lab[k]] = 1; t = time.time(); G = elements(S, gens); lev = {"none": lambda l: not any(l), "first": lambda l: not any(l[1:]), "all": lambda l: True}; Z = {}
    for i, (p, f, c, l_) in enumerate(G):
        q, sg = S.apply(p, f, X); F, Fh, e, l, s = R.feat(q); F, Fh = F @ M, Fh @ M; l0 = l if i == 0 else l0; v = c * sg * s * np.exp(l - l0)
        for nm, inc in lev.items():
            if not inc(l_): continue
            z = Z.setdefault(nm, dict(a=0, r=0, e=0, f=0, h=0, m=0)); z["a"] = z["a"] + v; z["r"] = z["r"] + v * v; z["m"] += 1; z["e"] = z["e"] + v * e; z["f"] = z["f"] + v[:, None] * F; z["h"] = z["h"] + v[:, None] * Fh
    d = {}
    for nm, z in Z.items(): r = 1 / np.sqrt(z["r"] * z["m"]); d.update({f"{nm}_a": z["a"] * r, f"{nm}_e": z["e"] * r, f"{nm}_f": (z["f"] * r[:, None]).astype(np.float32), f"{nm}_h": (z["h"] * r[:, None]).astype(np.float32)})      # already divided by the square root of the sampled density
    np.savez(out, ch=np.tile(np.arange(nc), ns), L=S.L, x=X[-nc:], **d); print("collected", len(X), "x", len(G), round(time.time() - t, 1), "s", flush=True)
def collect2(path, out, nc, ns, thin, burn, seed, gens, rmax=1):
    """the same on samples of the full state; everything is measured from the present state, and psi0 itself is the last feature"""
    from sym import Sym
    S = Sym(path); C1, c0 = S.C, S.c0; R = prf.Resp(S.st, rmax=rmax); R1 = S.R; C = np.zeros(R.P); C.reshape(R.ncl, R.nsh, 128)[:, [R.shells.index(q) for q in R1.shells]] = C1.reshape(R1.ncl, R1.nsh, 128)
    lab, n = lfit.groups(1, R.ncl, dist=rmax, **SPEC); lab = lab.reshape(R.ncl, 6, 128)[:, :R.nsh].ravel(); M = np.zeros((len(lab), n)); k = lab >= 0; M[np.flatnonzero(k), lab[k]] = 1; G = elements(S, gens); x0 = None; D = {}; t = time.time(); r_ = None
    for it in range(ns):
        X = S.sample(nc, burn if it == 0 else 0, 1, thin, seed)[0] if it == 0 else S.more(X, thin); z = None
        for i, (p, f, c, l_) in enumerate(G):
            q, sg = S.apply(p, f, X); F, Fh, e, l, s = R.feat(q); phi = c0 + F @ C; l0 = l + np.log(np.abs(phi)) if i == 0 else l0; v = c * sg * s * np.exp(l - l0); A = np.c_[v * phi, v * (c0 * e + Fh @ C), v[:, None] * (F @ M), v, v[:, None] * (Fh @ M), v * e]; r = (v * phi) ** 2
            if i == 0: Z = {"none": [A, r, 1]}
            z = [A, r, 1] if z is None else [z[0] + A, z[1] + r, z[2] + 1]
        Z["all"] = z
        for nm, (A, r, m) in Z.items(): D.setdefault(nm, []).append((A / np.sqrt(r * m)[:, None]).astype(np.float32))
        if it % 4 == 3 or it == ns - 1:
            d = {}
            for nm, v in D.items(): A = np.concatenate(v); d.update({f"{nm}_a": A[:, 0], f"{nm}_e": A[:, 1], f"{nm}_f": A[:, 2:n + 3], f"{nm}_h": A[:, n + 3:]})
            np.savez(out, ch=np.tile(np.arange(nc), it + 1), L=S.L, x=X, **d); print(it + 1, round(time.time() - t, 1), flush=True)
def labels2(R, rmax): lab, n = lfit.groups(1, R.ncl, dist=rmax, ch=lfit.NM, iso=False); return lab.reshape(R.ncl, 6, 128)[:, :R.nsh].ravel(), n
def sub(r, st, dist):
    """drop the features beyond a distance: 1 keeps on-site and neighbours; psi0, the last feature, stays"""
    if dist == 2: return r
    R = prf.Resp(st, rmax=2); lab, n = labels2(R, 2); far = np.unique(lab[np.arange(len(lab)) // 128 % R.nsh >= 3]); far = far[far >= 0]; r = [q.copy() for q in r]; r[2][:, far] = 0; r[3][:, far] = 0; return r
def solve(a, e, F, Hh, regs):
    n = (a * a).sum(); mu = a @ F / n; A = F - np.outer(a, mu); B = Hh - np.outer(e, mu); E = a @ e / n; sd = np.sqrt((A * A).sum(0) / n); keep = sd > 1e-5; sd = np.where(keep, sd, 1); A = A / sd * keep; B = B / sd * keep; S = A.T @ A / n; h = A.T @ B / n; g = A.T @ (e - E * a) / n
    return mu, [-np.linalg.solve(h - E * S + w * np.eye(len(g)), g) / sd * keep for w in regs]
def load(fs, nm): z = [np.load(f) for f in fs]; r = [np.concatenate([q[f"{nm}_{k}"] for q in z]).astype(np.float64) for k in "aefh"]; o = 0; ch = []; [ch.append(q["ch"] + 1000 * i) for i, q in enumerate(z)]; return r, np.concatenate(ch), int(z[0]["L"])
def cv(r, ch, L, regs=REG, k=8):
    a, e, F, Hh = r; u = np.unique(ch); fold = np.searchsorted(u, ch) % k; T = np.zeros((k, len(regs) + 1, 2)); 
    for j in range(k):
        t = fold == j; mu, cs = solve(a[~t], e[~t], F[~t], Hh[~t], regs); T[j, 0] = a[t] @ e[t], a[t] @ a[t]
        for i, c in enumerate(cs): p = a[t] * (1 - mu @ c) + F[t] @ c; q = e[t] * (1 - mu @ c) + Hh[t] @ c; T[j, i + 1] = p @ q, p @ p
    E = T[:, :, 0].sum(0) / T[:, :, 1].sum(0) / L; J = np.array([np.delete(T, j, 0).sum(0) for j in range(k)]); J = J[:, :, 0] / J[:, :, 1] / L; se = np.sqrt((k - 1) / k * ((J - J.mean(0)) ** 2).sum(0)); D = J - J[:, :1]; sd = np.sqrt((k - 1) / k * ((D - D.mean(0)) ** 2).sum(0)); return E, se, sd
if __name__ == "__main__":
    c = sys.argv[1]
    if c == "collect": collect(sys.argv[2], sys.argv[3], *map(int, sys.argv[4:9]), sys.argv[9])
    if c == "collect2": SPEC["iso"] = False; collect2(sys.argv[2], sys.argv[3], *map(int, sys.argv[4:9]), sys.argv[9], int(sys.argv[10]) if len(sys.argv) > 10 else 1)
    if c == "fit":
        for nm in [q for q in ("none", "first", "all") if q + "_a" in np.load(sys.argv[2]).files]: r, ch, L = load(sys.argv[2:], nm); E, se, sd = cv(r, ch, L); print(f"{nm:6s} n {len(ch)} norm {(r[0] ** 2).mean():.3f} E {E[0]:.5f}({se[0]:.5f}) with response " + "  ".join(f"{w}: {a:.5f}({b:.5f}) gain {E[0]-a:.5f}({s:.5f})" for w, a, b, s in zip(REG, E[1:], se[1:], sd[1:])), flush=True)
    if c == "fit2":
        st, d = ppf.load(sys.argv[2])
        for nm in ("none", "all"):
            r, ch, L = load(sys.argv[3:], nm)
            for k in (1, 2): E, se, sd = cv(sub(r, st, k), ch, L, [.03, .1, .3, 1, 3]); print(f"{nm:5s} range {k} n {len(ch)} norm {(r[0] ** 2).mean():.3f} E {E[0]:.5f}({se[0]:.5f}) refit " + "  ".join(f"{w}: gain {E[0]-a:.5f}({s:.5f})" for w, a, s in zip(REG, E[1:], sd[1:])), flush=True)
    if c == "save2":      # save2 state.npz OUT.npz reg range out.npz ...
        st, d = ppf.load(sys.argv[2]); R = prf.Resp(st, rmax=2); lab, n = labels2(R, 2); r, ch, L = load(sys.argv[6:], "all"); mu, (q,) = solve(*sub(r, st, int(sys.argv[5])), [float(sys.argv[4])]); k = 1 - mu @ q; C = np.zeros(R.P); from sym import resp; R1 = resp(st, d); C.reshape(R.ncl, R.nsh, 128)[:, [R.shells.index(z) for z in R1.shells]] = d["coef"].reshape(R1.ncl, R1.nsh, 128)
        st.save(sys.argv[3], coef=k * C + np.where(lab >= 0, q[np.maximum(lab, 0)], 0.0), c0=k * float(d["c0"]) + q[n], x=np.load(sys.argv[6])["x"], it=0); print("k", k, "c0", k * float(d["c0"]) + q[n])
    if c == "save": st, d = ppf.load(sys.argv[2]); lab, n = labels(prf.Resp(st)); r, ch, L = load(sys.argv[6:], sys.argv[5]); mu, (q,) = solve(*r, [float(sys.argv[4])]); st.save(sys.argv[3], coef=np.where(lab >= 0, q[np.maximum(lab, 0)], 0.0), c0=1 - mu @ q, x=np.load(sys.argv[6])["x"], it=0)
