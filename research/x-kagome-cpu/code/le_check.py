import itertools, numpy as np, pair
L=M=2; N=12; n=6
c = pair.dirac(L,M,1,-1)
bonds = list(zip(c.bi.tolist(), c.bj.tolist()))
f = c.f
def psi(x):
    up = np.nonzero(x>0)[0]; dn = np.nonzero(x<0)[0]
    # determinant of f[up, dn]; also site-order sign? pair state definition uses ordered lists of up and down sites
    return np.linalg.det(f[np.ix_(up, dn)])
cfgs = []
for ups in itertools.combinations(range(N), n):
    x = -np.ones(N, int); x[list(ups)] = 1; cfgs.append(x)
X = np.array(cfgs, np.int32)
o, r, e = c.probe(X, pair.HOST)
maxd = 0; maxrel = 0; nsing=0
for k, x in enumerate(X):
    p = psi(x)
    if abs(p) < 1e-12:
        nsing += 1; continue
    E = 0.0
    for i, j in bonds:
        if x[i] == x[j]:
            E += 0.25
        else:
            y = x.copy(); y[i], y[j] = y[j], y[i]
            E += 0.5 * psi(y) / p - 0.25
    d = abs(E - o[k, 2]); maxd = max(maxd, d)
    # log abs
    maxrel = max(maxrel, abs(np.log(abs(p)) - o[k, 0]))
print('configs', len(X), 'near-zero psi', nsing, 'max |E_L diff|', maxd, 'max |log|psi| diff|', maxrel)
print('mean E_L over nonsingular? sample', o[:3, 2])
