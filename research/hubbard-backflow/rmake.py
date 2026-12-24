"""state with the response fitted on all samples: rmake.py state features reg out 'dict(...)' """
import sys, numpy as np, cbf, rbf, rfit
st, d = cbf.load(sys.argv[1]); F, B, e, ch = rfit.load(sys.argv[2]); diag = F.shape[1] // ((st.geo.lam + 1) // 2 * 128) == 4; R = rbf.Resp(st, diag=diag); lab, n = R.labels(**eval(sys.argv[5], vars(rbf))); mu, (c,) = rfit.solve(rfit.reduce(F, lab, n), rfit.reduce(B, lab, n), e, [float(sys.argv[3])]); a = rfit.energy(rfit.reduce(F, lab, n), rfit.reduce(B, lab, n), e, mu, c)[3]
st.save(sys.argv[4], coef=rbf.expand(c, lab), c0=1 - mu @ c, tau=.4, diag=diag, x=np.load(sys.argv[2] + "_chain.npz")["x"]); print("K", n, "n", len(e), "c0", 1 - mu @ c, "factor mean, spread, least", a.mean(), a.std(), a.min())
