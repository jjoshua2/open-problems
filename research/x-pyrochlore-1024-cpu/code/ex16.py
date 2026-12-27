import numpy as np, itertools, pair, mf
kind, ext = 'pyrochlore-cubic', (1,1,1)
N, b, c = mf.pyro(kind, ext)
cfgs = []
for ups in itertools.combinations(range(N), N//2):
    x = -np.ones(N, int); x[list(ups)] = 1; cfgs.append(x)
X = np.array(cfgs, np.int32)
idx = {tuple(x): k for k, x in enumerate(X)}
def exact_var(f):
    cell = pair.Cell(N, b, 1., f)
    o, r, e = cell.probe(X, pair.HOST)
    amp = np.array([np.linalg.det(f[np.ix_(np.nonzero(x>0)[0], np.nonzero(x<0)[0])]) for x in X])
    w = amp**2
    EL = o[:, 0]
    ok = w > 1e-18 * w.max()
    return float((w*EL).sum()/w.sum()/N), int((~ok).sum()), float(np.abs(EL[ok]-e[ok]).max())
for signs in itertools.product((1,-1), repeat=3):
    h = mf.hop(kind, ext, signs)
    ev, vec = np.linalg.eigh(h)
    f, gap, e = mf.fs(h)
    E, ns, derr = exact_var(f)
    print(signs, 'gap %.4f' % gap, 'E/N %.6f' % E, 'near-zero amps', ns, 'probe mismatch', derr)
print('ED per site SS', -0.5168, 'listed 1024', -0.488002197)
