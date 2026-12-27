"""C4 stripe symmetrization: Psi = psi_col + c * psi_row, both striped-Marshall Jastrows (row = columns rotated by 90 degrees).
Reports host energies of each piece and of the sum for c = +1 and -1, reweighted from samples of |psi_col|^2 and of |psi_row|^2.
python c4.py host.npz [chains] [count]"""
import sys, numpy as np, jas
z = np.load(sys.argv[1]); C = int(sys.argv[2]) if len(sys.argv) > 2 else 16; n = int(sys.argv[3]) if len(sys.argv) > 3 else 20
L, J2 = int(z["L"]), float(z["J2"]); N = L * L
V = z["V"]
# rotate the Jastrow by 90 degrees: site (x, y) -> (y, L-1-x); index = x*L + y
perm = np.array([(y) * L + (L - 1 - x) for x in range(L) for y in range(L)])  # new index of old site
Vr = np.empty_like(V); Vr[np.ix_(perm, perm)] = V
jc = jas.Jas(L, J2, 0); jc.setv(V)
jr = jas.Jas(L, J2, 1); jr.setv(Vr)
def logpsi(jm, X):
    o, r = jm.evaluate(X, True); return o[:, 2] + 1j * np.pi * (o[:, 3] < 0), o[:, 0], r
bi, bj, J = jc.b[:, 0], jc.b[:, 1], jc.J; NB = len(J)
def energies(X):
    """local energies of psi_c, psi_r and psi_c + c psi_r"""
    lc, Ec, rc = logpsi(jc, X); lr, Er, rr = logpsi(jr, X)
    # ratios psi(x_b)/psi(x) for each piece, signed
    out = {}
    S = len(X)
    diag = (np.where(X[:, bi] == X[:, bj], 1, -1) * J / 4).sum(1)
    # relative amplitude
    d = (lr - lc); d = d - np.max(d.real)  # stable? use logs relative
    rel = np.exp(lr - lc)
    res = {}
    for c in (1.0, -1.0):
        res[c] = diag.copy()
    Ec2 = diag.copy(); Er2 = diag.copy()
    for b in range(NB):
        anti = X[:, bi[b]] != X[:, bj[b]]
        if not anti.any(): continue
        T = X[anti].copy(); T[:, bi[b]] *= -1; T[:, bj[b]] *= -1
        lc2, _, _ = logpsi(jc, T); lr2, _, _ = logpsi(jr, T)
        rc_b = np.exp(lc2 - lc[anti]); rr_b = np.exp(lr2 - lr[anti])
        h = 0.5 * J[b]
        Ec2[anti] += h * rc_b.real
        Er2[anti] += h * rr_b.real
        for c in (1.0, -1.0):
            num = rc_b + c * rel[anti] * rr_b
            den = 1 + c * rel[anti]
            res[c][anti] += h * (num / den).real
    return Ec2, Er2, res, np.abs(rel)
samples = []
for jm, sd in ((jc, 5), (jr, 6)):
    x = jm.start(C, sd)
    x, xs, o, f, a = jm.sample(x, sd, 80, n, 3, 0)
    samples.append(xs.reshape(-1, N))
for name, X in zip(("col", "row"), samples):
    Ec, Er, res, amp = energies(X)
    # weights for target |psi_c + c psi_r|^2 relative to sampling distribution
    lc, _, _ = logpsi(jc, X); lr, _, _ = logpsi(jr, X)
    src = lc if name == "col" else lr
    line = [name]
    for lab, E, lp in (("col", Ec, lc), ("row", Er, lr)):
        wt = np.exp(2 * (lp.real - src.real)); line.append("%s %.6f" % (lab, np.sum(wt * E) / np.sum(wt) / N))
    for c in (1.0, -1.0):
        lp = lc + np.log(1 + c * np.exp(lr - lc))
        wt = np.exp(2 * (lp.real - src.real)); line.append("sum%+d %.6f" % (c, np.sum(wt * E_ if (E_ := res[c]) is not None else 0) / np.sum(wt) / N))
    print("  ".join(line), "median |psi_r/psi_c| %.3g" % np.median(amp), flush=True)
