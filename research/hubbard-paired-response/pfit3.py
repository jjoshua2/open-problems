import sys, numpy as np; sys.path.insert(0, '/home/user/rt2'); import fit, lfit
z = np.load(sys.argv[1]); F, H_, e, ch = z['f'], z['fh'], z['e'], z['ch']; L = int(z['L']); nc = int(z['ncl']); fit.L = L; m = F.shape[1] // nc // 128; print(len(e), e.mean() / L, 'shells', m)
for spec in ('ch=NM,dist=1', 'ch=NM,dist=2', "ch=['hop','hi','hj','ph'],dist=2", "ch=D9,dist=2"):
    lab, n = lfit.groups(1, nc, **eval(f'dict({spec})', vars(lfit))); lab = lab.reshape(nc, 6, 128)[:, :m].ravel(); A, B = fit.reduce(F, lab, n), fit.reduce(H_, lab, n); E, s, w = fit.cv(A, B, e, ch, [.1, .3, 1, 3], k=8); print(f'{spec:36s} K {n:4d} ' + ' '.join(f'{r}:{a*1e5:+.0f}({b*1e5:.0f},{x:.2f})' for r, a, b, x in zip([.1, .3, 1, 3], E, s, w)))
