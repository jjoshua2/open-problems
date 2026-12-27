import numpy as np, sys
sys.path.insert(0, 'src')
from rew import prep
name, seed = sys.argv[1], sys.argv[2]
z = np.load(f'src/tab_{name}_{seed}.npz')
T, X, C = z['T'], z['X'], int(z['C'])
bonds = [tuple(map(int, b)) for b in z['bonds']]
N = X.shape[1]
P = prep(T, X, bonds)
nb = len(bonds)
W = T[:, :nb, 2]

def varE(c1, c2, wcut=1e4):
    Gn = 1 + c1 * P['En'] + c2 * P['Qn']
    bad = np.abs(W) > wcut
    Gn = np.where(bad, 1 + c1 * P['En'], Gn)
    G0 = 1 + c1 * P['E0'] + c2 * P['Q0']
    HPhi = P['diag'] * G0 + (P['h'] * Gn).sum(1)
    num = G0 * HPhi; den = G0 ** 2
    good = np.isfinite(num) & np.isfinite(den)
    m = num[good].sum() / den[good].sum() / N
    nc = np.where(good, num, 0).reshape(C, -1).sum(1)
    dc = np.where(good, den, 0).reshape(C, -1).sum(1)
    se = (nc / dc).std(ddof=1) / np.sqrt(C) / N
    return m, se

res = []
for c1 in np.arange(-0.05, 0.45, 0.025):
    for c2 in np.arange(-0.02, 0.0201, 0.0025):
        m, se = varE(c1, c2)
        res.append((m, se, c1, c2))
for r in sorted(res)[:8]:
    print('%.6f +- %.6f  c1 %.3f c2 %.4f' % r)
print('c2=0 best:')
for r in sorted([r for r in res if abs(r[3]) < 1e-12])[:3]:
    print('%.6f +- %.6f  c1 %.3f c2 %.4f' % r)
