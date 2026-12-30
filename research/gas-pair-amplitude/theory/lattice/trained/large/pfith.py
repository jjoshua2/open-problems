"""linear fit with the parent's local energy as an extra term, held out by chains: pfith.py state.npz features.npz [out.npz reg]"""
import sys, numpy as np; sys.path.insert(1, '/home/user/rt2'); import fit, lfit, ppf
st, d = ppf.load(sys.argv[1]); z = np.load(sys.argv[2]); L = int(z['L']); nc = int(z['ncl']); F, H_, e, ch = z['f'], z['fh'], z['e'], z['ch']; fit.L = L; nf = F.shape[1] - 2; m = nf // nc // 128; C = d['coef']; c0 = float(d['c0'])
lab, n = lfit.groups(1, nc, ch=lfit.NM); lab = lab.reshape(nc, 6, 128)[:, :m].ravel(); R, HR = fit.reduce(F[:, :nf], lab, n), fit.reduce(H_[:, :nf], lab, n); one, h1 = F[:, nf], H_[:, nf]; x, hx = F[:, nf + 1], H_[:, nf + 1]; Ep = np.median(x / one)
x, hx = x - Ep * one, hx - Ep * h1; K = 16; g = ch % K; col = lambda *v: np.stack(v, 1)
print('samples %d, energy %.6f +- %.6f, var/L %.3f; parent energy along the samples %.5f per site, spread of its deviation times weight %.3g' % (len(e), e.mean() / L, np.array([e[ch == c].mean() for c in range(ch.max() + 1)]).std() / L / (ch.max() + 1) ** .5, e.var() / L, Ep / L, x.std()))
def cv(name, A, B, regs):
    best = None
    for r in regs:
        num = np.zeros(K); den = np.zeros(K); b0 = np.zeros(K); cs = []; w4 = w2 = 0
        for j in range(K):
            t = g == j; mu, (c,) = fit.solve(A[~t], B[~t], e[~t], [r]); a = 1 + A[t] @ c - mu @ c; b = e[t] + B[t] @ c - e[t] * (mu @ c); num[j], den[j], b0[j] = (a * b).sum(), (a * a).sum(), e[t].sum(); cs.append(c); w2 += (a * a).sum(); w4 += (a ** 4).sum()
        n_ = np.bincount(g, minlength=K); full = num.sum() / den.sum() - b0.sum() / n_.sum(); J = np.array([(num.sum() - num[j]) / (den.sum() - den[j]) - (b0.sum() - b0[j]) / (n_.sum() - n_[j]) for j in range(K)]); er = ((K - 1) * J.var()) ** .5
        print('%-46s ridge %-5g held-out change %+.6f +- %.6f per site, effective share %.2f' % (name, r, full / L, er / L, w2 ** 2 / w4 / len(e)), 'last coefficients', np.round(cs[0][-2:], 4), flush=True)
rg = (1e-3, .03, .3)
cv('parent only', col(one), col(h1), rg); cv('parent and H on it', col(one, x), col(h1, hx), rg); cv('response', R, HR, (.1, .3, 1)); cv('response, parent, H on parent', np.c_[R, x], np.c_[HR, hx], (.1, .3, 1))
if len(sys.argv) > 4:
    A, B = np.c_[R, x], np.c_[HR, hx]; mu, (c,) = fit.solve(A, B, e, [float(sys.argv[4])]); s0 = 1 - mu @ c        # psi2 / psi1 = s0 + c.g ; psi1 = psi0 (c0 + C.f)
    new = np.where(lab >= 0, c[np.maximum(lab, 0)], 0.); st.save(sys.argv[3], coef=s0 * C + new, c0=s0 * c0 - c[-1] * Ep, ce=s0 * (float(d["ce"]) if "ce" in d else 0.) + c[-1], Ep=Ep, x=z['x'], it=0)
