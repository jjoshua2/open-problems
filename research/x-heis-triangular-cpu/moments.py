import numpy as np, sys
sys.path.insert(0, 'src')
from rew import prep
from scipy.linalg import eigh
name, seed = sys.argv[1], sys.argv[2]
z = np.load(f'src/tab_{name}_{seed}.npz')
T, X, C = z['T'], z['X'], int(z['C'])
bonds = [tuple(map(int, b)) for b in z['bonds']]
N = X.shape[1]
P = prep(T, X, bonds)
EL, Q = P['E0'], P['Q0']
print(name, 'N', N, 'samples', len(X), 'base %.6f' % (EL.mean()/N))
# one Lanczos step via moments
mH = EL.mean(); mH2 = Q.mean(); mH3 = (EL * Q).mean()
S = np.array([[1, mH], [mH, mH2]])
Hm = np.array([[mH, mH2], [mH2, mH3]])
e, v = eigh(Hm, S)
print('one-step Lanczos %.6f  coeffs' % (e[0]/N), v[:, 0] / v[0, 0])
# chain spread
vals = []
for c in range(C):
    sl = slice(c, len(X), C)
    mH = EL[sl].mean(); mH2 = Q[sl].mean(); mH3 = (EL[sl]*Q[sl]).mean()
    S = np.array([[1, mH],[mH, mH2]]); Hm = np.array([[mH, mH2],[mH2, mH3]])
    vals.append(eigh(Hm, S)[0][0]/N)
vals = np.array(vals)
print('chain estimates mean %.6f sd %.6f' % (vals.mean(), vals.std(ddof=1)))
# local energy estimator scan for comparison

def varE(c1, c2):
    G0 = 1 + c1*EL + c2*Q
    Gn = 1 + c1*P['En'] + c2*P['Qn']
    HPhi = P['diag']*G0 + (P['h']*Gn).sum(1)
    return np.sum(G0*HPhi)/np.sum(G0*G0)/N
best = min(((varE(c1, 0), c1) for c1 in np.linspace(-0.2, 0.8, 41)), key=lambda r: r[0])
print('local-energy scan best poly1 %.6f at c1 %.3f' % best)
