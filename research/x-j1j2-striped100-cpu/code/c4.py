"""C4 stripe symmetrization: Psi = psi_col + c * psi_row (row = column state rotated by 90 degrees).
libjas holds one global lattice and V, so each orientation is activated before it is evaluated.
python c4.py host.npz [chains] [count]"""
import sys, numpy as np, jas
z = np.load(sys.argv[1]); C = int(sys.argv[2]) if len(sys.argv) > 2 else 16; n = int(sys.argv[3]) if len(sys.argv) > 3 else 20
L, J2 = int(z["L"]), float(z["J2"]); N = L * L
V = z["V"]
perm = np.array([y * L + (L - 1 - x) for x in range(L) for y in range(L)])   # new index of old site (x, y)
Vr = np.empty_like(V); Vr[np.ix_(perm, perm)] = V
eng = jas.Jas(L, J2, 0)
def activate(which):
    eng.orient = which
    jas._l.setup(N, len(eng.J), eng.b[:, 0].copy(), eng.b[:, 1].copy(), eng.J, which)
    eng.setv(V if which == 0 else Vr)
def logpsi(which, X, want2=True):
    activate(which)
    o, r = eng.evaluate(X, want2)
    return o[:, 2] + 1j * np.pi * (o[:, 3] < 0), o, r
bi, bj, J = eng.b[:, 0], eng.b[:, 1], eng.J; NB = len(J)

def local_sums(X):
    lc, oc, rc = logpsi(0, X); lr, orr, rr = logpsi(1, X)
    rel = np.exp(lr - lc)
    diag = (np.where(X[:, bi] == X[:, bj], 1, -1) * J / 4).sum(1)
    Ec = diag.astype(complex); Er = diag.astype(complex); Sp = diag.astype(complex); Sm = diag.astype(complex)
    for b in range(NB):
        anti = X[:, bi[b]] != X[:, bj[b]]
        if not anti.any(): continue
        T = X[anti].copy(); T[:, bi[b]] *= -1; T[:, bj[b]] *= -1
        lc2, _, _ = logpsi(0, T, False); lr2, _, _ = logpsi(1, T, False)
        a = np.exp(lc2 - lc[anti]); c_ = np.exp(lr2 - lr[anti])
        h = 0.5 * J[b]
        Ec[anti] += h * a; Er[anti] += h * c_
        for c, acc in ((1, Sp), (-1, Sm)):
            den = 1 + c * rel[anti]
            num = a + c * rel[anti] * c_
            acc[anti] += h * np.where(np.abs(den) > 1e-12, num / np.where(np.abs(den) > 1e-12, den, 1), 0)
    return lc, lr, rel, Ec.real, Er.real, Sp.real, Sm.real

def report(name, X, src):
    lc, lr, rel, Ec, Er, Sp, Sm = local_sums(X)
    src_lp = lc if src == 0 else lr
    out = [name]
    for lab, E, lp in (("col", Ec, lc), ("row", Er, lr)):
        wt = np.exp(2 * (lp.real - src_lp.real)); out.append("%s %.6f" % (lab, np.sum(wt * E) / wt.sum() / N))
    for lab, E, c in (("sum+1", Sp, 1), ("sum-1", Sm, -1)):
        lp = np.log(np.exp(lc) + c * np.exp(lr))
        wt = np.exp(2 * (lp.real - src_lp.real)); ok = np.isfinite(wt) & np.isfinite(E)
        out.append("%s %.6f" % (lab, np.sum(wt[ok] * E[ok]) / wt[ok].sum() / N))
    print("  ".join(out), "median |psi_r/psi_c| %.3g  frac |rel| in [0.5,2] %.3f" % (np.median(np.abs(rel)), np.mean((np.abs(rel) > .5) & (np.abs(rel) < 2))), flush=True)

for which, sd, name in ((0, 5, "sampled col"), (1, 6, "sampled row")):
    activate(which)
    x = eng.start(C, sd)
    x, xs, o, f, a = eng.sample(x, sd, 80, n, 3, 0)
    report(name, xs.reshape(-1, N), which)
