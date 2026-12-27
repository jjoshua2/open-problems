import numpy as np, itertools
from flux8 import solve_mod
from lat import pyro

def hopping(ext, name, twist=(0,0,0)):
    fu, fd = {'uniform': (np.pi/2, np.pi/2), 'staggered': (np.pi/2, -np.pi/2), 'zero': (0,0)}[name]
    N, b, phi, err = solve_mod(ext, fu, fd)
    _, bonds, c = pyro('pyrochlore-cubic', ext)
    assert bonds == b
    h = np.zeros((N, N), complex)
    vecs = np.eye(3)
    L = np.array(ext, float)
    for n, (i, j) in enumerate(b):
        g = np.exp(1j * phi[n])
        # boundary twist: if bond crosses boundary
        d = c[j] - c[i]
        best = d; bk = (0,0,0)
        for k in itertools.product((-1,0,1), repeat=3):
            dd = d + np.array(k) * L
            if np.linalg.norm(dd) < np.linalg.norm(best) - 1e-9:
                best = dd; bk = k
        for a in range(3):
            if bk[a] != 0:
                g *= np.exp(1j * np.pi * twist[a] * np.sign(bk[a]) * (-1 if False else 1))
                # sign of crossing direction: bk is image shift added to d = c[j]-c[i]; crossing + direction if bk negative? 
        h[i, j] = -g
        h[j, i] = -np.conj(g)
    return h, b

def exact(ext, name, twist):
    h, b = hopping(ext, name, twist)
    ev, vec = np.linalg.eigh(h)
    N = len(h); n = N//2
    gap = ev[n] - ev[n-1]
    U = vec[:, :n]
    cfgs = []
    for ups in itertools.combinations(range(N), n):
        x = -np.ones(N, int); x[list(ups)] = 1; cfgs.append(x)
    X = np.array(cfgs)
    idx = {tuple(x): k for k, x in enumerate(X)}
    amp = np.array([np.linalg.det(U[np.nonzero(x>0)[0]]) * np.linalg.det(U[np.nonzero(x<0)[0]]) for x in X])
    w = np.abs(amp)**2
    num = 0.0
    zeros = int((w <= 1e-18 * w.max()).sum())
    for k, x in enumerate(X):
        if w[k] == 0: continue
        E = 0.0
        for i, j in b:
            if x[i] == x[j]:
                E += 0.25
            else:
                y = x.copy(); y[i], y[j] = y[j], y[i]
                E += 0.5 * (amp[idx[tuple(y)]] / amp[k]).real - 0.25
        num += w[k] * E
    return num / w.sum() / N, gap, zeros, ev

if __name__ == '__main__':
    for name in ['zero', 'uniform', 'staggered']:
        for twist in itertools.product((0, 1), repeat=3):
            E, gap, zeros, ev = exact((1,1,1), name, twist)
            print(name, twist, 'E/N %.6f' % E, 'gap %.4f' % gap, 'zeros', zeros, flush=True)
