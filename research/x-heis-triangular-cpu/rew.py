import numpy as np, sys

def prep(T, X, bonds):
    S = len(X); nb = len(bonds)
    E0 = T[:, -1, 0]; Q0 = T[:, -1, 2] + E0 ** 2
    En = T[:, :nb, 0]; Qn = T[:, :nb, 2] + En ** 2
    h = T[:, :nb, 3]
    diag = np.zeros(S)
    for bi_, (i, j) in enumerate(bonds):
        diag += np.where(X[:, i] == X[:, j], 0.25, -0.25)
    return dict(E0=E0, Q0=Q0, En=En, Qn=Qn, h=h, diag=diag)

def eloc(P, c1, c2, c3=0.0):
    G0 = 1 + c1 * P['E0'] + c2 * P['Q0'] + c3 * P['E0'] ** 2
    Gn = 1 + c1 * P['En'] + c2 * P['Qn'] + c3 * P['En'] ** 2
    with np.errstate(divide='ignore', invalid='ignore'):
        E = P['diag'] + (P['h'] * Gn / G0[:, None]).sum(1)
    return E, G0

def stats(E, G0, C, N):
    w = G0 ** 2
    good = np.isfinite(E) & np.isfinite(w)
    w = np.where(good, w, 0); E = np.where(good, E, 0)
    num = (w * E).reshape(C, -1).sum(1); den = w.reshape(C, -1).sum(1)
    ec = num / den
    m = num.sum() / den.sum()
    # chain jackknife-ish SE
    se = ec.std(ddof=1) / np.sqrt(C)
    ess = w.sum() ** 2 / (w ** 2).sum() / len(w)
    return m / N, se / N, ess, ec / N

def hill(E, G0, frac=0.02):
    w = G0 ** 2
    # tail of local energy? Hill on |E| deviations weighted. Use weighted samples of |E - median|
    return None

if __name__ == '__main__':
    name, seed = sys.argv[1], sys.argv[2]
    z = np.load(f'src/tab_{name}_{seed}.npz')
    T, X, C = z['T'], z['X'], int(z['C'])
    bonds = [tuple(b) for b in z['bonds']]
    N = X.shape[1]
    P = prep(T, X, bonds)
    m, se, ess, ec = stats(*eloc(P, 0, 0), C, N)
    print('base %.6f +- %.6f ess %.3f' % (m, se, ess))
    best = []
    for c1 in np.arange(-0.2, 0.61, 0.025):
        E, G = eloc(P, c1, 0)
        m, se, ess, ec = stats(E, G, C, N)
        best.append((m, se, ess, c1, 0))
    for r in sorted(best)[:3]: print('poly1 %.6f +- %.6f ess %.3f c1 %.3f c %.3f' % tuple(r))
    best = []
    for c1 in np.arange(0.0, 0.61, 0.025):
        for c2 in np.arange(-0.05, 0.151, 0.005):
            E, G = eloc(P, c1, c2)
            m, se, ess, ec = stats(E, G, C, N)
            best.append((m, se, ess, c1, c2))
    for r in sorted(best)[:5]: print('lan2 %.6f +- %.6f ess %.3f c1 %.3f c2 %.3f' % tuple(r))
    best = []
    for c1 in np.arange(0.0, 0.61, 0.025):
        for c3 in np.arange(-0.02, 0.061, 0.005):
            E, G = eloc(P, c1, 0, c3)
            m, se, ess, ec = stats(E, G, C, N)
            best.append((m, se, ess, c1, c3))
    for r in sorted(best)[:3]: print('poly2 %.6f +- %.6f ess %.3f c1 %.3f c3 %.3f' % tuple(r))
