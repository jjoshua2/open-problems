"""held-out gain of the response from the features of rfeats.py: rfit.py features state [diag] ; specs below. Also returns the fitted coefficients (fit)"""
import sys, glob, re, numpy as np, cbf, rbf
NC = 128
def load(pat, kmax=None):
    fs = sorted(glob.glob(pat + "_[0-9]*.npz"), key=lambda s: int(re.findall(r"_(\d+)\.npz", s)[0]))[:kmax]; ds = [np.load(f) for f in fs]; F, B, e = (np.concatenate([d[k] for d in ds]) for k in ("f", "fh", "e")); return F, B, e, np.concatenate([np.arange(len(d["e"])) % NC for d in ds])
def reduce(A, lab, n):
    k = lab >= 0; o = np.argsort(lab[k], kind="stable"); A = A[:, k][:, o]; l = lab[k][o]; st = np.r_[0, np.flatnonzero(np.diff(l)) + 1]; out = np.zeros((len(A), n)); out[:, l[st]] = np.add.reduceat(A, st, axis=1); return out
def solve(F, B, e, regs):
    """lowest energy of psi0 (1 + c.(f - mu)) to second order: (h - E S + reg) c = -g, features scaled to unit spread"""
    n = len(e); mu = F.mean(0); A = F - mu; H = B - np.outer(e, mu); sd = A.std(0); ok = sd > 1e-6; sd = np.where(ok, sd, 1); A = A / sd * ok; H = H / sd * ok; S = A.T @ A / n; h = A.T @ H / n; h = (h + h.T) / 2; E = e.mean(); g = A.T @ (e - E) / n; return mu, [-np.linalg.solve(h - E * S + w * np.eye(len(g)), g) / sd * ok for w in regs]
def energy(F, B, e, mu, c): a = 1 + F @ c - mu @ c; b = e + B @ c - e * (mu @ c); return (a * b).sum(), (a * a).sum(), (a ** 4).sum(), a, b
def cv(F, B, e, ch, regs, k=4):
    r = np.zeros((k, len(regs), 3)); d = np.zeros((k, len(regs)))
    for j in range(k):
        t = ch % k == j; mu, cs = solve(F[~t], B[~t], e[~t], regs)
        for i, c in enumerate(cs): r[j, i] = energy(F[t], B[t], e[t], mu, c)[:3]; d[j, i] = r[j, i, 0] / r[j, i, 1] - e[t].mean()
    s = r.sum(0); return s[:, 0] / s[:, 1] - e.mean(), d.std(0, ddof=1) / k ** .5, s[:, 1] ** 2 / s[:, 2] / len(e)
SPECS = [dict(shells=(0,), ch=rbf.D9), dict(ch=rbf.D9, shells=(0, 1, 2)), dict(shells=(0, 1, 2)), dict(shells=(0, 1, 2), iso=False), dict(shells=(0, 1, 2), pos=True), dict(), dict(pos=True)]
if __name__ == "__main__":
    st, _ = cbf.load(sys.argv[2]); L = st.geo.L; F, B, e, ch = load(sys.argv[1]); diag = F.shape[1] // ((st.geo.lam + 1) // 2 * 128) == 4; R = rbf.Resp(st, diag=diag); print(f"n {len(e)} E0 {e.mean() / L:.5f} var/L {e.var() / L:.4f} diagonal bonds {diag}"); regs = [.1, .3, 1, 3]
    for sp in SPECS:
        if not diag and "shells" not in sp: continue
        lab, n = R.labels(**sp); E, s, w = cv(reduce(F, lab, n), reduce(B, lab, n), e, ch, regs); print(f"{str({k: (v if k != 'ch' else 'site ops') for k, v in sp.items()}):46s} K {n:4d} " + " ".join(f"{r}:{a / L * 1e5:+.0f}({b / L * 1e5:.0f},ess {x:.2f})" for r, a, b, x in zip(regs, E, s, w)), flush=True)
