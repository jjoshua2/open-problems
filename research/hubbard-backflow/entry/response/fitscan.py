"""held-out gains of the linear fit for several groupings: fitscan.py features.npz"""
import sys, numpy as np, fit, lfit
z = np.load(sys.argv[1]); F, H_, e, ch = z['f'], z['fh'], z['e'], z['ch']; L = int(z['L']); nc = int(z['ncl']); fit.L = L; m = F.shape[1] // nc // 128; nch = ch.max() + 1; print(sys.argv[1], len(e), 'ncl', nc, 'shells', m, e.mean() / L, '+-', e.reshape(-1, nch).mean(0).std() / L / nch ** .5, 'var/L', e.var() / L, flush=True)
regs = [.03, .1, .3, 1]
for spec in ('ch=T6', 'ch=NM', 'ch=NM,iso=False', 'ch=NM,pos=True', 'ch=NM,iso=False,pos=True'):
    lab, n = lfit.groups(1, nc, **eval(f'dict({spec})', vars(lfit))); lab = lab.reshape(nc, 6, 128)[:, :m].ravel(); A, B = fit.reduce(F, lab, n), fit.reduce(H_, lab, n); E, s, w = fit.cv(A, B, e, ch, regs, k=8); print(f'{spec:28s} K {n:4d} ' + ' '.join(f'{r}:{a*1e5:+.0f}({b*1e5:.0f},{x:.2f})' for r, a, b, x in zip(regs, E, s, w)), flush=True)
