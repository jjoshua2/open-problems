"""refit on samples of the full state: pfit4.py state.npz features.npz [out.npz spec reg]. Shift is measured from the present coefficients."""
import sys, numpy as np; sys.path.insert(1, '/home/user/rt2'); import fit, lfit, ppf
z = np.load(sys.argv[2]); F, H_, e, ch = z['f'], z['fh'], z['e'], z['ch']; L = int(z['L']); nc = int(z['ncl']); fit.L = L; m = F.shape[1] // nc // 128; nch = ch.max() + 1; print(len(e), e.mean() / L, '+-', e.reshape(-1, nch).mean(0).std() / L / nch ** .5, 'var/L', e.var() / L)
S = ('ch=NM', 'ch=NM,iso=False', 'ch=NM,pos=True', 'ch=NM,iso=False,pos=True')
def red(spec): lab, n = lfit.groups(1, nc, **eval(f'dict({spec})', vars(lfit))); lab = lab.reshape(nc, 6, 128)[:, :m].ravel(); return lab, n, fit.reduce(F, lab, n), fit.reduce(H_, lab, n)
if len(sys.argv) < 4:
    for spec in S: lab, n, A, B = red(spec); E, s, w = fit.cv(A, B, e, ch, [.1, .3, 1, 3, 10], k=8); print(f'{spec:28s} K {n:4d} ' + ' '.join(f'{r}:{a*1e5:+.0f}({b*1e5:.0f},{x:.2f})' for r, a, b, x in zip([.1, .3, 1, 3, 10], E, s, w)))
else:
    st, d = ppf.load(sys.argv[1]); lab, n, A, B = red(sys.argv[4]); mu, (c,) = fit.solve(A, B, e, [float(sys.argv[5])]); dc = np.where(lab >= 0, c[np.maximum(lab, 0)], 0.0); k = 1 - mu @ c      # psi' = phi (k + sum c f / phi) = k (c0 + C.f) + c.f
    st.save(sys.argv[3], coef=k * d['coef'] + dc, c0=k * float(d['c0']), x=z['x'], it=0)
