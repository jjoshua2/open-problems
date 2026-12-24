"""Stochastic reconfiguration of a paired state THROUGH the sum over lattice symmetries: minimises the energy of P psi, P psi(x) = sum_g chi_g s_g(x) psi(g x).
Samples come from |psi|^2; {g x} over the group then samples q = sum_g |psi(g x)|^2 / |G|, and every average uses a = P psi / sqrt(q |G|), bounded by 1. Same update rule as pairtrain.py. Resumes from --out."""
import argparse, json, os, time, numpy as np, scipy.linalg as sl, hubbf as H, cbf, ppf
from sym import Sym
from projfit import elements
ap = argparse.ArgumentParser(); A = ap.add_argument; A("--init"); A("--out", required=True); A("--group", required=True); A("--chains", type=int, default=256); A("--per", type=int, default=8); A("--thin", type=int, default=2); A("--burn", type=int, default=40); A("--steps", type=int, default=50)
A("--lr", type=float, default=1.0); A("--lr_end", type=float, default=0); A("--shift", type=float, default=.01); A("--b1", type=float, default=.95); A("--b2", type=float, default=.995); A("--maxnorm", type=float, default=.3); A("--minutes", type=float, default=20); A("--gradcheck", action="store_true")
a = ap.parse_args(); T0 = time.time(); ck = a.out + ".npz"; log = open(a.out + ".log", "a")
def say(*s): t = " ".join(map(str, s)); print(t, flush=True); log.write(t + "\n"); log.flush()
S = Sym(ck if os.path.exists(ck) else a.init); st, d = S.st, S.d; assert S.R is None, "train psi0, then fit the response"; G = elements(S, a.group); nG = len(G); dF = d["dF"]; L = S.L
cls = cbf.classes(st.geo); nT = cls["n"]; nP = nT + len(dF); sc = np.append(1 / np.sqrt(cls["size"]), np.ones(len(dF))).astype(np.float32); nc = a.chains; x = d["x"][np.arange(nc) % len(d["x"])].astype(np.int8).copy(); res = os.path.exists(ck) and "sym" in d; it = int(d["it"]) if res else 0
rng = d["rng"].copy() if res and len(d["rng"]) == nc else H.seeds(nc, 77 + it); v2, prev = (d["v2"].copy(), d["prev"].copy()) if res else (np.ones(nP), np.zeros(nP)); say(json.dumps(vars(a)), "group", nG, "params", nP); st.run(x, rng, burn=a.burn, ns=0, eloc=False)
def save(): st.save(ck, x=x, rng=rng, it=it, v2=v2, prev=prev, dF=dF, sym=a.group)
def gather(st, X, deriv=True):
    """a = P psi, h = H P psi, D = d P psi, all over sqrt(sum_g |psi_g|^2); n and u the same for the bare state"""
    n = len(X); a_ = np.zeros(n); h = np.zeros(n); r = np.zeros(n); D = np.zeros((n, nP), np.float32) if deriv else None; e0 = None
    for i, (p, f, c, _) in enumerate(G):
        q, sg = S.apply(p, f, X); e, l, s, _, bad = st.evaluate(q); assert not bad
        if i == 0: l0 = l; e0 = e
        v = c * sg * s * np.exp(np.clip(l - l0, -300, 300)); r += v * v; a_ += v; h += v * e
        if deriv: _, O, bad = st.derivatives(q, cls, dF); assert not bad; O *= sc; D += v[:, None].astype(np.float32) * O
    r = np.sqrt(r); 
    if deriv: D /= r[:, None].astype(np.float32)
    return a_ / r, h / r, D, e0
def energy(a_, h): 
    a_, h = a_.reshape(-1, nc), h.reshape(-1, nc); N_, D_ = (a_ * h).sum(0), (a_ * a_).sum(0); E = N_.sum() / D_.sum(); return E, np.sqrt(((N_ - E * D_) ** 2).sum()) / D_.sum() * np.sqrt(nc / (nc - 1))
def direction(a_, h, D):
    E, _ = energy(a_, h); m = (a_ * a_).sum(); O = a_.astype(np.float32) @ D / m; B = D - np.outer(a_, O).astype(np.float32); w = h - E * a_; k = 6 * 1.4826 * np.median(np.abs(w)); w = np.clip(w, -k, k) / L; return (B.T @ B).astype(np.float64) / m, B.T @ w.astype(np.float32) / m
if a.gradcheck:                                    # derivative of the reweighted energy on fixed samples against the formula (no clipping matters only slightly)
    X = st.run(x, rng, ns=2, thin=2)[0].reshape(-1, L); a0, h0, D0, e0 = gather(st, X); k = np.random.default_rng(1).normal(size=nP) * 1e-4; _, l0, s0, *_ = st.evaluate(X, eloc=False); up = lambda t: st.updated(cls, t * k * sc, dF)
    def ap_(z): 
        A1, H1, _, _ = gather(z, X, False); return A1, H1
    P0 = a0; num = []
    for t in (1, -1):
        z = up(t); _, l1, s1, *_ = z.evaluate(X, eloc=False); A1, _, _, _ = gather(z, X, False)
        r1 = [None]; tot = 0; rr = 0
        for (p, f, c, _) in G: q, sg = S.apply(p, f, X); _, l, s, *_ = z.evaluate(q, eloc=False); v = c * sg * s * np.exp(l - l0); tot = tot + v; rr = rr + v * v
        num.append(tot)
    rr = 0
    for (p, f, c, _) in G: q, sg = S.apply(p, f, X); _, l, s, *_ = st.evaluate(q, eloc=False); rr = rr + np.exp(2 * (l - l0))
    num = (num[0] - num[1]) / 2 / np.sqrt(rr); ana = D0 @ k.astype(np.float32); print("d(P psi) numeric against formula: corr", np.corrcoef(num, ana)[0, 1], "rel err", np.linalg.norm(num - ana) / np.linalg.norm(num)); raise SystemExit
end = it + a.steps; first = it; rate = lambda i: a.lr * (a.lr_end / a.lr) ** ((i - first) / max(a.steps - 1, 1)) if a.lr_end else a.lr; hist = []
while it < end and time.time() - T0 < 60 * a.minutes:
    t0 = time.time(); oc, _, _, info = st.run(x, rng, ns=a.per, thin=a.thin, every=8, eloc=False); t1 = time.time(); aa, h, D, e0 = gather(st, oc.reshape(-1, L)); t2 = time.time(); cbf.lib.cthreads(4); E, err = energy(aa, h)
    M, f = direction(aa, h, D); lam = a.shift * np.maximum(np.sqrt(v2), 1e-8); M[np.diag_indices(nP)] += lam; step = sl.solve(M, -rate(it) * f + a.b1 * lam * prev, assume_a="pos"); nrm = np.linalg.norm(step)
    if nrm > a.maxnorm: step *= a.maxnorm / nrm
    if not np.isfinite(step).all() or info[2]: say("stopped", info); break
    v2 = a.b2 * v2 + (step - prev) ** 2; prev = step; st = st.updated(cls, step * sc, dF); k = np.abs(st.F).max(); st.F /= k; dF = dF / k; it += 1; hist.append((E / L, e0.mean() / L)); H10 = np.mean(hist[-10:], 0)
    say(f"{it} EP {E / L:.5f} +- {err / L:.5f} E0 {e0.mean() / L:.5f} last10 {H10[0]:.5f} {H10[1]:.5f} norm {(aa ** 2).mean():.3f} |d| {nrm:.3g} acc {info[0]:.3f} t {t1 - t0:.1f}+{t2 - t1:.1f}+{time.time() - t2:.1f}")
    if it % 5 == 0: save()
save()
