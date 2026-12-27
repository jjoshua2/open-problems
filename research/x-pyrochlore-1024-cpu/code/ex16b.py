import numpy as np, itertools, pair, mf
kind, ext = 'pyrochlore-cubic', (1,1,1)
N, b, c = mf.pyro(kind, ext)
cfgs = []
for ups in itertools.combinations(range(N), N//2):
    x = -np.ones(N, int); x[list(ups)] = 1; cfgs.append(x)
X = np.array(cfgs)
idx = {tuple(x): k for k, x in enumerate(X)}
def var_energy(amp):
    w = amp**2; num = 0.0
    for k, x in enumerate(X):
        if w[k] == 0: continue
        E = 0.0
        for i, j in b:
            if x[i] == x[j]: E += 0.25
            else:
                y = x.copy(); y[i], y[j] = y[j], y[i]
                E += 0.5 * amp[idx[tuple(y)]] / amp[k] - 0.25
        num += w[k] * E
    return num / w.sum() / N, int((w <= 1e-20*w.max()).sum())
for signs in itertools.product((1,-1), repeat=3):
    h = mf.hop(kind, ext, signs)
    ev, vec = np.linalg.eigh(h)
    n = N//2
    # degeneracy at fermi
    occ = vec[:, :n]
    sl = np.array([np.linalg.det(occ[np.nonzero(x>0)[0]]) * np.linalg.det(occ[np.nonzero(x<0)[0]]) for x in X])
    f = occ @ occ.T
    pa = np.array([np.linalg.det(f[np.ix_(np.nonzero(x>0)[0], np.nonzero(x<0)[0])]) for x in X])
    Es, zs = var_energy(sl)
    Ep, zp = var_energy(pa)
    # ratio
    m = np.abs(sl) > 1e-10
    rat = pa[m]/sl[m]
    print(signs, 'slater %.6f zeros %d' % (Es, zs), 'pair %.6f zeros %d' % (Ep, zp), 'ratio std', np.std(rat/np.abs(rat)) if m.any() else None, 'rank', np.linalg.matrix_rank(f, 1e-8))
