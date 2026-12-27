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
# Phi / psi = 1 + c1 EL + c2 Q
# (H Phi)/psi = diag * Phi/psi + sum_b H_{x xb} Phi(xb)/psi(x)
# H_{x xb} Phi(xb)/psi(x) = h_b * (psi_b/psi) / (0.5 * psi_b/psi) ... h_b = 0.5 * psi_b/psi
# Phi(xb)/psi(x) = (psi_b/psi) * G_b = 2 h_b * G_b
# contribution = 0.5 * Phi(xb)/psi(x) = h_b * G_b

def energy(c1, c2):
    G0 = 1 + c1 * P['E0'] + c2 * P['Q0']
    Gn = 1 + c1 * P['En'] + c2 * P['Qn']
    HPhi = P['diag'] * G0 + (P['h'] * Gn).sum(1)
    w = G0 ** 2
    bad = ~np.isfinite(HPhi) | ~np.isfinite(G0) | (np.abs(G0) > 1e6)
    # also neighbor blowups
    return G0, HPhi, bad

def report(c1, c2):
    G0, HPhi, bad = energy(c1, c2)
    w = G0 ** 2
    num = np.where(bad, 0, G0 * HPhi)
    den = np.where(bad, 0, w)
    m = num.sum() / den.sum() / N
    nc = num.reshape(C, -1).sum(1); dc = den.reshape(C, -1).sum(1)
    se = (nc / dc).std(ddof=1) / np.sqrt(C) / N
    return m, se, bad.mean()

print(name, 'samples', len(X))
for c1 in np.arange(-0.05, 0.51, 0.025):
    m, se, bf = report(c1, 0)
    print('c1 %.3f  E %.6f +- %.6f  bad %.4f' % (c1, m, se, bf))
print('--- detail')
for c1 in [0.0, 0.01, 0.02, 0.025, 0.03, 0.04]:
    G0, HPhi, bad = energy(c1, 0)
    el = HPhi / G0
    contrib = G0 * HPhi
    print('c1', c1, 'el quant', np.quantile(el, [0, 0.001, 0.01, 0.5, 0.99, 0.999, 1]))
    print('   G0 quant', np.quantile(G0, [0, 0.001, 0.01, 0.5, 0.99, 1]), 'min |G0|', np.min(np.abs(G0)))
    order = np.argsort(-np.abs(contrib))
    print('   top contrib', contrib[order[:5]], 'G0', G0[order[:5]], 'el', el[order[:5]])
