import sys, numpy as np; sys.path.insert(0, '/home/user/rt2'); import fit, lfit
zs = [np.load(f) for f in sys.argv[1:]]; F, H_, e, ch = (np.concatenate([z[k] for z in zs]) for k in ('f', 'fh', 'e', 'ch')); L = int(zs[0]['L']); nc = int(zs[0]['ncl']); fit.L = L; regs = [.03, .1, .3, 1, 3]
print('n', len(e), 'E0', round(e.mean() / L, 5), 'var/L', round(e.var() / L, 4)); m = F.shape[1] // nc // 128
for spec in ('ch=NM', 'ch=D9', 'ch=NM,dist=0', "ch=['hop','hi','hj','ph']", "ch=['ph']", 'ch=NM,pos=True'):
    lab, n = lfit.groups(1, nc, **eval(f'dict({spec})', vars(lfit))); lab = lab.reshape(nc, 6, 128)[:, :m].ravel(); A, B = fit.reduce(F, lab, n), fit.reduce(H_, lab, n); E, s, w = fit.cv(A, B, e, ch, regs, k=8); print(f'{spec:30s} K {n:4d} ' + ' '.join(f'{r}:{a*1e5:+.0f}({b*1e5:.0f},{x:.2f})' for r, a, b, x in zip(regs, E, s, w)))
