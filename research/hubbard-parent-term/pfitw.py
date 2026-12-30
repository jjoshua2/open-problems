"""pfith.py with a ridge on the response numbers only: pfitw.py state features [out ridge]"""
import sys; av = sys.argv; sys.argv = av[:3]; import io, contextlib
with contextlib.redirect_stdout(io.StringIO()): exec(open('pfith.py').read().split("rg = (1e-3")[0])
def solve(F, H, e, regs):
    n = len(e); mu = F.mean(0); A = F - mu; B = H - np.outer(e, mu); sd = A.std(0); keep = sd > 1e-5; sd = np.where(keep, sd, 1); A = A / sd * keep; B = B / sd * keep; S = A.T @ A / n; h = A.T @ B / n; E = e.mean(); g_ = A.T @ (e - E) / n; w = np.ones(len(sd)); w[-2:] = 1e-3; w[~keep] = 1e6; out = []
    for r in regs: out.append(-np.linalg.solve(h - E * S + np.diag(np.where(keep, np.maximum(w * r, 1e-3), 1.)), g_) / sd * keep)
    return mu, out
fit.solve = solve; A, B = np.c_[R, one, x], np.c_[HR, h1, hx]
cv('all, ridge on the response only', A, B, (.3, 1, 3, 10, 30, 1000))
if len(av) > 4:
    mu, (c,) = solve(A, B, e, [float(av[4])]); s0 = 1 - mu @ c; new = np.where(lab >= 0, c[np.maximum(lab, 0)] * (lab >= 0), 0.); st.save(av[3], coef=s0 * C + new, c0=s0 * c0 + c[-2] - c[-1] * Ep, ce=s0 * (float(d['ce']) if 'ce' in d else 0.) + c[-1], Ep=Ep, x=z['x'], it=0)
